version 1.0

task reportree {
  meta {
    description: "ReporTree: hierarchical clustering of a pairwise allele-distance matrix at one or several thresholds, with stable cluster names across runs (--nomenclature-file) and optional hierarchical nomenclature code."
  }
  input {
    # Square pairwise distance matrix (csv/tsv), e.g. the output of the Allele_Clustering task.
    # Sample names must be in the first column and/or in the header row.
    File distance_matrix
    # Prefix of all output files
    String prefix
    # Comma-separated allele-difference thresholds, integers or ranges: "5,10,20" or "2-10,20".
    # Thresholds are inclusive (5 = samples with <= 5 differences are in the same cluster).
    String thresholds
    # Hierarchical clustering method: single, complete, average, weighted, centroid, median or ward.
    # complete = every pair of samples in a cluster is within the threshold
    String hc_method = "complete"
    # *_partitions.tsv of a previous ReporTree run (same hc_method and thresholds). Used to keep cluster names stable.
    # An empty or missing file is ignored (first run).
    File? previous_partitions
    # Add a hierarchical nomenclature code (coarsest -> finest threshold, e.g. C3-C2-C1). Ignored if thresholds contain ranges.
    Boolean nomenclature_code = true
    # Optional full metadata table (tsv). First column = sample name. A column named "date" (or "collection_date"), format YYYY-MM-DD, enables date statistics.
    File? metadata_tsv
    # Optional: used with collection_dates to build the metadata table when metadata_tsv is not provided (same order, same length)
    Array[String]? samplenames
    Array[String]? collection_dates
    # Optional: extra metadata columns to summarize per cluster (comma-separated)
    String? columns_summary_report

    String docker = "insapathogenomics/reportree:v2.7.2"
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
  }
  String out_prefix = sub(prefix, "[^A-Za-z0-9._-]", "_")
  File samplenames_file = write_lines(select_first([samplenames, []]))
  File dates_file = write_lines(select_first([collection_dates, []]))
  command <<<
    set -euo pipefail

    # ---------------------------------------------------------------- validate inputs
    THRESHOLDS=$(echo "~{thresholds}" | tr -d '[:space:]')
    if ! [[ "${THRESHOLDS}" =~ ^[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*$ ]]; then
      echo "ERROR: thresholds must be comma-separated integers or ranges (e.g. 5,10,20 or 2-10), got: '~{thresholds}'" >&2
      exit 1
    fi
    case "~{hc_method}" in
      single|complete|average|weighted|centroid|median|ward) ;;
      *) echo "ERROR: hc_method must be one of single, complete, average, weighted, centroid, median, ward" >&2; exit 1 ;;
    esac

    # ---------------------------------------------------------------- prepare ReporTree inputs
    cat << 'PYEOF' > prepare_reportree_inputs.py
    import argparse
    import csv
    import re
    import sys

    import pandas as pd


    def sanitize(name):
        # same character replacement as PulseNet 2.0 DistanceMatrix.read_profile_dict
        return re.sub(r"[\(\)\ \,\"\';]", "_", str(name).strip())


    def is_number(value):
        try:
            float(value)
            return True
        except ValueError:
            return False


    def read_matrix(path):
        with open(path, newline="") as handle:
            first_line = handle.readline()
            handle.seek(0)
            delimiter = max([",", "\t", ";"], key=first_line.count)
            rows = [r for r in csv.reader(handle, delimiter=delimiter) if r]
        if len(rows) < 2:
            sys.exit("ERROR: the distance matrix has fewer than 2 rows")
        width = len(rows[0])
        header = rows[0][1:]
        first_col = [r[0] for r in rows[1:]]
        if is_number(rows[0][0]) and all(is_number(n) for n in header + first_col):
            sys.exit("ERROR: the distance matrix has no sample names (only numbers were found in the header and first column)")
        if len(rows) == width and sorted(header) == sorted(first_col):
            # header row + sample names in the first column
            names = first_col
            body = [r[1:] for r in rows[1:]]
        elif len(rows) == width - 1:
            # no header row, sample names in the first column
            names = [r[0] for r in rows]
            body = [r[1:] for r in rows]
        elif len(rows) == width + 1:
            # header row with sample names, no name column
            names = rows[0]
            body = rows[1:]
        else:
            sys.exit(
                "ERROR: cannot interpret the distance matrix layout ({} rows x {} columns). "
                "Expected a square matrix with sample names in the header and/or the first column.".format(len(rows), width)
            )
        names = [sanitize(n) for n in names]
        if len(set(names)) != len(names):
            sys.exit("ERROR: duplicated sample names in the distance matrix after sanitization")
        if any(len(r) != len(names) for r in body):
            sys.exit("ERROR: the distance matrix is not square")
        df = pd.DataFrame(body, index=names, columns=names).astype(float)
        if (df.values < 0).any():
            sys.exit("ERROR: negative distances found in the distance matrix")
        if (df.round(0) == df).all().all():
            df = df.astype(int)
        else:
            df = df.round(4)
        return df


    def build_metadata(names, metadata_tsv, samplenames, dates):
        if metadata_tsv:
            meta = pd.read_csv(metadata_tsv, sep="\t", dtype=str, keep_default_na=False)
            meta.rename(columns={meta.columns[0]: "sample"}, inplace=True)
            meta["sample"] = meta["sample"].map(sanitize)
            meta = meta.drop_duplicates(subset="sample", keep="first")
            if "date" not in meta.columns and "collection_date" in meta.columns:
                meta["date"] = meta["collection_date"]
            if not (set(meta["sample"]) & set(names)):
                sys.exit("ERROR: none of the samples of the distance matrix were found in the metadata table")
            missing = [n for n in names if n not in set(meta["sample"])]
            if missing:
                print("WARNING: {} sample(s) of the distance matrix are absent from the metadata table: {}".format(len(missing), ", ".join(missing[:20])))
        else:
            meta = pd.DataFrame({"sample": names})
            if dates:
                if not samplenames or len(samplenames) != len(dates):
                    sys.exit("ERROR: samplenames and collection_dates must be provided together and have the same length")
                lookup = dict(zip([sanitize(s) for s in samplenames], dates))
                meta["date"] = [lookup.get(n, "") for n in names]
                if not any(n in lookup for n in names):
                    sys.exit("ERROR: none of the samplenames match the sample names of the distance matrix")
        return meta.set_index("sample").reindex(names).fillna("").reset_index()


    def read_lines(path):
        with open(path) as handle:
            return [line.rstrip("\n") for line in handle if line.strip() != ""]


    def main():
        parser = argparse.ArgumentParser()
        parser.add_argument("--matrix", required=True)
        parser.add_argument("--metadata", default="")
        parser.add_argument("--samplenames", default="")
        parser.add_argument("--dates", default="")
        args = parser.parse_args()

        dist = read_matrix(args.matrix)
        names = list(dist.index)
        samplenames = read_lines(args.samplenames) if args.samplenames else []
        dates = read_lines(args.dates) if args.dates else []
        meta = build_metadata(names, args.metadata, samplenames, dates)

        dist.index.name = "sample"
        dist.to_csv("reportree_distance_matrix.tsv", sep="\t")
        meta.to_csv("reportree_metadata.tsv", sep="\t", index=False)
        with open("SAMPLE_COUNT", "w") as handle:
            handle.write(str(len(names)))
        print("Distance matrix: {} samples; metadata columns: {}".format(len(names), ", ".join(meta.columns)))


    main()
    PYEOF
    python3 prepare_reportree_inputs.py \
      --matrix ~{distance_matrix} \
      ~{"--metadata " + metadata_tsv} \
      ~{if defined(collection_dates) then "--samplenames " + samplenames_file + " --dates " + dates_file else ""}

    # ---------------------------------------------------------------- build ReporTree arguments
    HC_THRESHOLDS=""
    IFS=',' read -ra THRESHOLD_ARRAY <<< "${THRESHOLDS}"
    for T in "${THRESHOLD_ARRAY[@]}"; do
      HC_THRESHOLDS="${HC_THRESHOLDS:+${HC_THRESHOLDS},}~{hc_method}-${T}"
    done

    NOMENCLATURE_ARGS=""
    if [[ -n "~{previous_partitions}" && -s "~{previous_partitions}" ]]; then
      NOMENCLATURE_ARGS="--nomenclature-file ~{previous_partitions}"
      echo "Using previous partitions to keep cluster names stable"
    else
      echo "No previous partitions provided: clusters are named from scratch"
    fi

    CODE_ARGS=""
    if [[ "~{nomenclature_code}" == "true" ]]; then
      if [[ "${THRESHOLDS}" == *-* ]]; then
        echo "WARNING: thresholds contain ranges, hierarchical nomenclature code is skipped"
      else
        CODE_LEVELS=$(echo "${THRESHOLDS}" | tr ',' '\n' | sort -rn -u | sed "s/^/~{hc_method}-/" | paste -sd, -)
        CODE_ARGS="--nomenclature-code-levels ${CODE_LEVELS}"
      fi
    fi

    COLUMNS="~{default="" columns_summary_report}"
    if awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="date") f=1} END{exit !f}' reportree_metadata.tsv; then
      if [[ "${COLUMNS}" != *first_seq_date* ]]; then
        COLUMNS="${COLUMNS:+${COLUMNS},}first_seq_date,last_seq_date,timespan_days"
      fi
    fi
    SUMMARY_ARGS=""
    if [[ -n "${COLUMNS}" ]]; then
      SUMMARY_ARGS="--columns_summary_report ${COLUMNS}"
    fi

    # ---------------------------------------------------------------- run ReporTree
    reportree.py --version > REPORTREE_VERSION_RAW
    echo "ReporTree $(head -n 1 REPORTREE_VERSION_RAW | sed 's/^version: *//; s/ *$//')" | tee REPORTREE_VERSION

    reportree.py \
      -m reportree_metadata.tsv \
      -d_mx reportree_distance_matrix.tsv \
      -out ~{out_prefix} \
      --HC-threshold "${HC_THRESHOLDS}" \
      ${NOMENCLATURE_ARGS} \
      ${CODE_ARGS} \
      ${SUMMARY_ARGS}

    test -s ~{out_prefix}_partitions.tsv

    # the code summary file name contains the run date: give it a fixed name
    shopt -s nullglob
    for F in ~{out_prefix}_nomenclature_code_*_summary.tsv; do
      cp "${F}" ~{out_prefix}_nomenclature_code_summary.tsv
    done

    # add one <threshold>_status column per partition to the per-sample report:
    # unchanged / increase / merged / split / new (combinations such as split+merged are possible)
    cat << 'PYEOF' > add_cluster_status.py
    import os
    import re
    import sys

    import pandas as pd


    def label(change):
        c = change.strip()
        if c == "new":
            return "new"
        if c == "kept (none)":
            return "unchanged"
        inner = c[c.find("(") + 1:c.rfind(")")] if "(" in c else ""
        names = {"split": "split", "merge": "merged", "increase": "increase"}
        parts = [names[t] for t in inner.split("_") if t in names]
        return "+".join(parts) if parts else c


    prefix = sys.argv[1]
    meta_path = prefix + "_metadata_w_partitions.tsv"
    changes_path = prefix + "_nomenclature_changes.tsv"
    meta = pd.read_csv(meta_path, sep="\t", dtype=str, keep_default_na=False)
    partition_columns = [c for c in meta.columns if re.match(r"^[a-z]+-[0-9]+x[0-9.]+$", c)]
    lookup = {}
    if os.path.exists(changes_path):
        changes = pd.read_csv(changes_path, sep="\t", dtype=str, keep_default_na=False)
        new_name_column = changes.columns[4]
        for _, row in changes.iterrows():
            lookup[(row["partition"], row[new_name_column])] = label(row["nomenclature_change"])
    default = "" if lookup else "new"
    for column in partition_columns:
        meta[column + "_status"] = [lookup.get((column, name), default) for name in meta[column]]
    meta.to_csv(meta_path, sep="\t", index=False)
    PYEOF
    python3 add_cluster_status.py ~{out_prefix}
  >>>
  output {
    String reportree_version = read_string("REPORTREE_VERSION")
    String reportree_docker = docker
    Int reportree_sample_count = read_int("SAMPLE_COUNT")
    # keep this file as previous_partitions of the next run (run on the full set of samples every time)
    File reportree_partitions = "~{out_prefix}_partitions.tsv"
    File reportree_metadata_w_partitions = "~{out_prefix}_metadata_w_partitions.tsv"
    File reportree_cluster_composition = "~{out_prefix}_clusterComposition.tsv"
    File? reportree_partitions_summary = "~{out_prefix}_partitions_summary.tsv"
    File? reportree_nomenclature_changes = "~{out_prefix}_nomenclature_changes.tsv"
    File? reportree_nomenclature_code_summary = "~{out_prefix}_nomenclature_code_summary.tsv"
    File? reportree_dendrogram = "~{out_prefix}_~{hc_method}_HC.nwk"
    File reportree_log = "~{out_prefix}.log"
    File reportree_input_distance_matrix = "reportree_distance_matrix.tsv"
    File reportree_input_metadata = "reportree_metadata.tsv"
  }
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: cpu
    disks: "local-disk " + disk_size + " SSD"
    disk: disk_size + " GB"
    preemptible: 1
    maxRetries: 0
  }
}
