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
    # single = a sample joins a cluster if it is within the threshold of at least one sample of the cluster; complete = every pair of samples of a cluster is within the threshold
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
    # Optional: allele_calling_result of each sample, same order as samplenames. Samples that are not PASS are excluded.
    Array[String]? allele_calling_results
    # Optional: extra metadata columns to summarize per cluster (comma-separated)
    String? columns_summary_report
    # Prefix put before the cluster number, for example "CAMPY-" gives CAMPY-12. Letters, digits, ".", "_" and "-" only. Keep the same prefix in every run.
    String cluster_prefix = ""
    # Description of the run (parameters and input files), recorded in the run info file. Built by the workflow.
    String run_description = ""

    String docker = "insapathogenomics/reportree:v2.7.2"
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
  }
  String out_prefix = sub(prefix, "[^A-Za-z0-9._-]", "_")
  File samplenames_file = write_lines(select_first([samplenames, []]))
  File dates_file = write_lines(select_first([collection_dates, []]))
  File results_file = write_lines(select_first([allele_calling_results, []]))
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

    if ! [[ "~{cluster_prefix}" =~ ^[A-Za-z0-9._-]*$ ]]; then
      echo "ERROR: cluster_prefix may only contain letters, digits, '.', '_' and '-'" >&2
      exit 1
    fi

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
        # kSNP4 with phandango_coloring = true adds ":c1" to the column names: remove it
        rows[0] = [rows[0][0]] + [re.sub(r":c1$", "", c) for c in rows[0][1:]]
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


    def keep_pass_samples(dist, samplenames, results):
        # drop the samples whose allele calling result is not PASS (samples unknown to the list are kept)
        if not results:
            return dist, 0
        if len(samplenames) != len(results):
            sys.exit("ERROR: samplenames and allele_calling_results must be provided together and have the same length")
        lookup = dict(zip([sanitize(s) for s in samplenames], [r.strip().upper() for r in results]))
        excluded = [n for n in dist.index if lookup.get(n, "PASS") != "PASS"]
        unknown = [n for n in dist.index if n not in lookup]
        if unknown:
            print("WARNING: {} sample(s) of the distance matrix are not in samplenames and were kept: {}".format(len(unknown), ", ".join(unknown[:20])))
        kept = dist.drop(index=excluded, columns=excluded)
        if len(kept) < 2:
            sys.exit("ERROR: fewer than 2 samples with PASS remain ({} excluded)".format(len(excluded)))
        print("Excluded {} sample(s) without PASS: {}".format(len(excluded), ", ".join(excluded[:20])))
        return kept, len(excluded)


    def build_metadata(names, metadata_tsv, samplenames, dates):
        if metadata_tsv:
            meta = pd.read_csv(metadata_tsv, sep="\t", dtype=str, keep_default_na=False)
            meta.columns = [re.sub(r"\s+", "_", str(c).strip()) for c in meta.columns]
            if len(set(meta.columns)) != len(meta.columns):
                sys.exit("ERROR: the metadata table has column names that become identical once spaces are replaced by _")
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
            return [line.rstrip("\n") for line in handle]


    def main():
        parser = argparse.ArgumentParser()
        parser.add_argument("--matrix", required=True)
        parser.add_argument("--metadata", default="")
        parser.add_argument("--samplenames", default="")
        parser.add_argument("--dates", default="")
        parser.add_argument("--results", default="")
        args = parser.parse_args()

        dist = read_matrix(args.matrix)
        samplenames = read_lines(args.samplenames) if args.samplenames else []
        results = read_lines(args.results) if args.results else []
        dates = read_lines(args.dates) if args.dates else []
        dist, excluded_count = keep_pass_samples(dist, samplenames, results)
        names = list(dist.index)
        meta = build_metadata(names, args.metadata, samplenames, dates)

        dist.index.name = "sample"
        dist.to_csv("reportree_distance_matrix.tsv", sep="\t")
        meta.to_csv("reportree_metadata.tsv", sep="\t", index=False)
        with open("SAMPLE_COUNT", "w") as handle:
            handle.write(str(len(names)))
        with open("EXCLUDED_COUNT", "w") as handle:
            handle.write(str(excluded_count))
        print("Distance matrix: {} samples; metadata columns: {}".format(len(names), ", ".join(meta.columns)))


    main()
    PYEOF
    python3 prepare_reportree_inputs.py \
      --matrix ~{distance_matrix} \
      ~{"--metadata " + metadata_tsv} \
      ~{if defined(samplenames) then "--samplenames " + samplenames_file else ""} \
      ~{if defined(collection_dates) then "--dates " + dates_file else ""} \
      ~{if defined(allele_calling_results) then "--results " + results_file else ""}

    # script that renames the clusters (numbers + prefix), orders the columns and adds the status columns
    cat << 'PYEOF' > cluster_names.py
    import csv
    import os
    import re
    import sys

    import pandas as pd

    PARTITION = re.compile(r"^([a-z]+)-([0-9]+)x[0-9.]+$")
    CLUSTER = re.compile(r"(?<![A-Za-z0-9])cluster_([0-9]+(?:\.[0-9]+)*)")


    def read_table(path):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


    def threshold_of(column):
        return int(PARTITION.match(column).group(2))


    def change_label(change):
        c = change.strip()
        if c == "new":
            return "new"
        if c == "kept (none)":
            return "unchanged"
        inner = c[c.find("(") + 1:c.rfind(")")] if "(" in c else ""
        names = {"split": "split", "merge": "merged", "increase": "increase"}
        parts = [names[t] for t in inner.split("_") if t in names]
        return "+".join(parts) if parts else c


    def display(value, prefix):
        # ReporTree name -> shown name: cluster_12 becomes <prefix>12 (singletons are left as they are)
        return CLUSTER.sub(lambda m: prefix + m.group(1), value)


    def code_part(value):
        if value.startswith("singleton_"):
            return "0"
        match = re.match(r"^cluster_(.+)$", value)
        return match.group(1) if match else value


    def read_names_table(path):
        # reads a names file saved by Excel or an editor: UTF-8 (with or without BOM), UTF-16 ("Unicode Text"),
        # tab, comma or semicolon separated, Windows or Unix line ends, blank trailing lines and columns
        raw = open(path, "rb").read()
        if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
            text = raw.decode("utf-16")
        else:
            try:
                text = raw.decode("utf-8-sig")
            except UnicodeDecodeError:
                text = raw.decode("cp1255", errors="replace")
        lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
        delimiter = max(["\t", ",", ";"], key=lines[0].count)
        rows = [[c.strip() for c in r] for r in csv.reader(lines, delimiter=delimiter)]
        rows = [r for r in rows if any(r)]
        if len(rows) < 2:
            sys.exit("ERROR: previous_partitions is empty or has no samples")
        width = max(len(r) for r in rows)
        rows = [r + [""] * (width - len(r)) for r in rows]
        keep = [i for i in range(width) if any(r[i] for r in rows)]
        rows = [[r[i] for i in keep] for r in rows]
        return pd.DataFrame(rows[1:], columns=rows[0])


    def to_native(prefix, source, target):
        # shown name -> ReporTree name, so that ReporTree keeps counting after the highest cluster number
        pattern = re.compile("^" + re.escape(prefix) + r"([0-9]+(?:\.[0-9]+)*)$")
        table = read_names_table(source)

        def back(value):
            match = pattern.match(value)
            return "cluster_" + match.group(1) if match else value

        for column in table.columns[1:]:
            table[column] = table[column].map(back)
        table.to_csv(target, sep="\t", index=False)


    def expected_columns(hc_thresholds):
        columns = []
        for token in hc_thresholds.split(","):
            span = re.match(r"^([a-z]+)-([0-9]+)-([0-9]+)$", token)
            single = re.match(r"^([a-z]+)-([0-9]+)$", token)
            if span:
                columns += ["%s-%dx1.0" % (span.group(1), n) for n in range(int(span.group(2)), int(span.group(3)) + 1)]
            elif single:
                columns.append("%s-%sx1.0" % (single.group(1), single.group(2)))
        return columns


    def check_previous(native, hc_thresholds, matrix):
        # fail loudly instead of silently ignoring a names file that does not fit this run
        table = read_table(native)
        expected = expected_columns(hc_thresholds)
        if not [c for c in expected if c in table.columns]:
            sys.exit("ERROR: previous_partitions has none of the columns of this run. Expected: {}. Found: {}. "
                     "Check the thresholds and the clustering method, and that it is the reportree_partitions file.".format(
                         ", ".join(expected), ", ".join(table.columns[1:]) or "none"))
        missing = [c for c in expected if c not in table.columns]
        if missing:
            print("WARNING: no previous names for {}: these columns are named from scratch".format(", ".join(missing)))
        with open(matrix) as handle:
            matrix_samples = set(line.split("\t")[0] for line in list(handle)[1:])
        previous_samples = set(table[table.columns[0]])
        common = matrix_samples & previous_samples
        if not common:
            sys.exit("ERROR: none of the samples of previous_partitions are in this run. Check that it is the file of the same set of samples.")
        print("Previous names: {} of the {} samples of this run are in previous_partitions".format(len(common), len(matrix_samples)))


    def sort_by_threshold(table, partition_column):
        key = table[partition_column].map(lambda p: threshold_of(p) if PARTITION.match(p) else -1)
        return table.assign(_threshold=key).sort_values("_threshold", ascending=False, kind="mergesort").drop(columns="_threshold")


    def finalize(prefix, out):
        meta_path = out + "_metadata_w_partitions.tsv"
        changes_path = out + "_nomenclature_changes.tsv"
        meta = read_table(meta_path)
        partition_columns = [c for c in meta.columns if PARTITION.match(c)]
        ordered = sorted(partition_columns, key=threshold_of, reverse=True)

        # status of each sample's cluster at each threshold, from ReporTree's record of changes (ReporTree names)
        lookup = {}
        changes = None
        if os.path.exists(changes_path):
            changes = read_table(changes_path)
            new_name_column = changes.columns[4]
            for _, row in changes.iterrows():
                lookup[(row["partition"], row[new_name_column])] = change_label(row["nomenclature_change"])
        default = "" if lookup else "new"
        for c in partition_columns:
            meta[c + "_status"] = [lookup.get((c, v), default) for v in meta[c]]

        # numeric code from the largest threshold to the smallest (0 = alone at that threshold)
        code_columns = [c for c in meta.columns if c.startswith("nomenclature_code")]
        if code_columns and ordered:
            meta[code_columns[0]] = ["-".join(code_part(row[c]) for c in ordered) for _, row in meta.iterrows()]

        for c in partition_columns:
            meta[c] = meta[c].map(lambda v: display(v, prefix))

        # columns: sample, code, then largest threshold first (each followed by its status), then the metadata
        status_columns = [c + "_status" for c in partition_columns]
        skip = set(partition_columns) | set(status_columns)
        columns = list(meta.columns)
        first = min([columns.index(c) for c in partition_columns]) if partition_columns else len(columns)
        head = [c for c in columns[:first] if c not in skip]
        block = [x for c in ordered for x in (c, c + "_status")]
        tail = [c for c in columns[first:] if c not in skip]
        meta[head + block + tail].to_csv(meta_path, sep="\t", index=False)

        # names file (the one to keep and to give back as previous_partitions)
        partitions_path = out + "_partitions.tsv"
        partitions = read_table(partitions_path)
        cols = list(partitions.columns[1:])
        for c in cols:
            partitions[c] = partitions[c].map(lambda v: display(v, prefix))
        new_order = [partitions.columns[0]] + sorted([c for c in cols if PARTITION.match(c)], key=threshold_of, reverse=True) + [c for c in cols if not PARTITION.match(c)]
        partitions[new_order].to_csv(partitions_path, sep="\t", index=False)

        for suffix in ("_clusterComposition.tsv", "_partitions_summary.tsv"):
            path = out + suffix
            if os.path.exists(path):
                table = read_table(path)
                table["cluster"] = table["cluster"].map(lambda v: display(v, prefix))
                sort_by_threshold(table, table.columns[0]).to_csv(path, sep="\t", index=False)

        if changes is not None:
            for c in changes.columns[1:-1]:
                changes[c] = changes[c].map(lambda v: display(v, prefix))
            changes.to_csv(changes_path, sep="\t", index=False)

        if code_columns:
            codes = sorted(set(meta[code_columns[0]]))
            pd.DataFrame({code_columns[0]: codes}).to_csv(out + "_nomenclature_code_summary.tsv", sep="\t", index=False)


    mode = sys.argv[1]
    if mode == "to-native":
        to_native(sys.argv[2], sys.argv[3], sys.argv[4])
    elif mode == "finalize":
        finalize(sys.argv[2], sys.argv[3])
    elif mode == "check-previous":
        check_previous(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit("unknown mode: " + mode)
    PYEOF

    # ---------------------------------------------------------------- build ReporTree arguments
    HC_THRESHOLDS=""
    IFS=',' read -ra THRESHOLD_ARRAY <<< "${THRESHOLDS}"
    for T in "${THRESHOLD_ARRAY[@]}"; do
      HC_THRESHOLDS="${HC_THRESHOLDS:+${HC_THRESHOLDS},}~{hc_method}-${T}"
    done

    NOMENCLATURE_ARGS=""
    if [[ -n "~{previous_partitions}" && -s "~{previous_partitions}" ]]; then
      # the shown names (prefix + number) are turned back into ReporTree names so that its numbering goes on
      python3 cluster_names.py to-native "~{cluster_prefix}" "~{previous_partitions}" previous_partitions_reportree.tsv
      python3 cluster_names.py check-previous previous_partitions_reportree.tsv "${HC_THRESHOLDS}" reportree_distance_matrix.tsv
      NOMENCLATURE_ARGS="--nomenclature-file previous_partitions_reportree.tsv"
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
    # the tree of the clustering (same method as the clusters), ready to load in GrapeTree
    cp ~{out_prefix}_~{hc_method}_HC.nwk ~{out_prefix}_tree.nwk

    # the code summary file name contains the run date: give it a fixed name
    shopt -s nullglob
    for F in ~{out_prefix}_nomenclature_code_*_summary.tsv; do
      cp "${F}" ~{out_prefix}_nomenclature_code_summary.tsv
    done

    # rename the clusters, order the columns, add the status columns and the numeric code
    python3 cluster_names.py finalize "~{cluster_prefix}" ~{out_prefix}

    # ---------------------------------------------------------------- document the run
    RUN_INFO=~{out_prefix}_run_info.tsv
    echo "~{run_description}" | tr ';' '\n' | sed 's/^ *//; /^$/d; s/=/\t/' > "${RUN_INFO}"
    {
      printf 'run_date_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
      printf 'reportree\t%s\n' "$(cat REPORTREE_VERSION)"
      printf 'reportree_docker\t%s\n' "~{docker}"
      printf 'hc_threshold_arguments\t%s\n' "${HC_THRESHOLDS}"
      printf 'cluster_prefix\t%s\n' "~{cluster_prefix}"
      printf 'samples_clustered\t%s\n' "$(cat SAMPLE_COUNT)"
      printf 'samples_excluded_not_pass\t%s\n' "$(cat EXCLUDED_COUNT)"
      printf 'columns_in_partitions\t%s\n' "$(head -n 1 ~{out_prefix}_partitions.tsv | cut -f2- | tr '\t' ',')"
    } >> "${RUN_INFO}"
    tr '\t' '=' < "${RUN_INFO}" | paste -sd'|' - > RUN_SUMMARY

    # ---------------------------------------------------------------- Excel workbook (values kept as text, so codes are never turned into dates)
    cat << 'PYEOF' > make_excel.py
    import csv
    import re
    import sys
    import zipfile
    from xml.sax.saxutils import escape

    NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    INTEGER = re.compile(r"^-?(0|[1-9][0-9]{0,14})$")
    BAD_XML = re.compile("[\x00-\x08\x0b\x0c\x0e-\x1f]")


    def column_letter(index):
        letters = ""
        index += 1
        while index:
            index, remainder = divmod(index - 1, 26)
            letters = chr(65 + remainder) + letters
        return letters


    def read_rows(path):
        with open(path, newline="", encoding="utf-8") as handle:
            return [row for row in csv.reader(handle, delimiter="\t")]


    def cell_xml(reference, value, header):
        value = BAD_XML.sub("", value)
        if header:
            style = ' s="1"'
        else:
            style = ' s="2"'
        if not header and INTEGER.match(value):
            # whole numbers stay numbers (no leading zeros, at most 15 digits)
            return '<c r="{}"><v>{}</v></c>'.format(reference, value)
        return '<c r="{}"{} t="inlineStr"><is><t xml:space="preserve">{}</t></is></c>'.format(reference, style, escape(value))


    def sheet_xml(rows, has_header):
        width = max([len(r) for r in rows] + [1])
        widths = [8] * width
        for row in rows[:500]:
            for i, value in enumerate(row):
                widths[i] = max(widths[i], min(len(value) + 2, 45))
        parts = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>', '<worksheet xmlns="{}">'.format(NS)]
        if has_header:
            parts.append('<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>')
        parts.append("<cols>" + "".join('<col min="{0}" max="{0}" width="{1}" customWidth="1"/>'.format(i + 1, w) for i, w in enumerate(widths)) + "</cols>")
        parts.append("<sheetData>")
        for r, row in enumerate(rows, start=1):
            header = has_header and r == 1
            cells = "".join(cell_xml(column_letter(i) + str(r), v, header) for i, v in enumerate(row))
            parts.append('<row r="{}">{}</row>'.format(r, cells))
        parts.append("</sheetData>")
        if has_header and len(rows) > 1:
            parts.append('<autoFilter ref="A1:{}{}"/>'.format(column_letter(width - 1), len(rows)))
        parts.append("</worksheet>")
        return "".join(parts)


    STYLES = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<styleSheet xmlns="{}">'
        '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
        '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
        '<fill><patternFill patternType="solid"><fgColor rgb="FFDCF2EF"/><bgColor indexed="64"/></patternFill></fill></fills>'
        '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
        '<cellXfs count="3"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
        '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"/>'
        '<xf numFmtId="49" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/></cellXfs>'
        '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
        "</styleSheet>"
    ).format(NS)


    def write_workbook(target, sheets):
        names = [name for name, _, _ in sheets]
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
            overrides = "".join('<Override PartName="/xl/worksheets/sheet{}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'.format(i + 1) for i in range(len(names)))
            archive.writestr("[Content_Types].xml",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                '<Default Extension="xml" ContentType="application/xml"/>'
                '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                + overrides + "</Types>")
            archive.writestr("_rels/.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" Type="{}/officeDocument" Target="xl/workbook.xml"/></Relationships>'.format(REL))
            sheet_tags = "".join('<sheet name="{}" sheetId="{}" r:id="rId{}"/>'.format(escape(n), i + 1, i + 1) for i, n in enumerate(names))
            archive.writestr("xl/workbook.xml",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<workbook xmlns="{}" xmlns:r="{}"><sheets>{}</sheets></workbook>'.format(NS, REL, sheet_tags))
            rels = "".join('<Relationship Id="rId{}" Type="{}/worksheet" Target="worksheets/sheet{}.xml"/>'.format(i + 1, REL, i + 1) for i in range(len(names)))
            rels += '<Relationship Id="rId{}" Type="{}/styles" Target="styles.xml"/>'.format(len(names) + 1, REL)
            archive.writestr("xl/_rels/workbook.xml.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' + rels + "</Relationships>")
            archive.writestr("xl/styles.xml", STYLES)
            for i, (name, rows, has_header) in enumerate(sheets):
                archive.writestr("xl/worksheets/sheet{}.xml".format(i + 1), sheet_xml(rows, has_header))


    # usage: make_excel.py output.xlsx sheet_name=file.tsv [sheet_name=file.tsv ...]   (run_info has no header row)
    target = sys.argv[1]
    sheets = []
    for argument in sys.argv[2:]:
        name, path = argument.split("=", 1)
        rows = read_rows(path)
        if rows:
            sheets.append((name[:31], rows, name != "run_info"))
    write_workbook(target, sheets)
    print("Excel workbook written: {} ({} sheets)".format(target, len(sheets)))
    PYEOF
    EXCEL_ARGS=("clusters_by_sample=~{out_prefix}_metadata_w_partitions.tsv" "partitions=~{out_prefix}_partitions.tsv" "cluster_composition=~{out_prefix}_clusterComposition.tsv")
    if [[ -f ~{out_prefix}_partitions_summary.tsv ]]; then
      EXCEL_ARGS+=("partitions_summary=~{out_prefix}_partitions_summary.tsv")
    fi
    if [[ -f ~{out_prefix}_nomenclature_changes.tsv ]]; then
      EXCEL_ARGS+=("nomenclature_changes=~{out_prefix}_nomenclature_changes.tsv")
    fi
    if [[ -f ~{out_prefix}_nomenclature_code_summary.tsv ]]; then
      EXCEL_ARGS+=("code_summary=~{out_prefix}_nomenclature_code_summary.tsv")
    fi
    EXCEL_ARGS+=("input_metadata=reportree_metadata.tsv" "run_info=~{out_prefix}_run_info.tsv")
    python3 make_excel.py ~{out_prefix}_reportree_report.xlsx "${EXCEL_ARGS[@]}"

    # ---------------------------------------------------------------- one zip with all the reports
    REPORTS_DIR=~{out_prefix}_reportree_reports
    mkdir "${REPORTS_DIR}"
    for F in ~{out_prefix}_tree.nwk ~{out_prefix}_metadata_w_partitions.tsv ~{out_prefix}_partitions.tsv \
             ~{out_prefix}_clusterComposition.tsv ~{out_prefix}_partitions_summary.tsv ~{out_prefix}_nomenclature_changes.tsv \
             ~{out_prefix}_nomenclature_code_summary.tsv ~{out_prefix}_run_info.tsv ~{out_prefix}.log \
             ~{out_prefix}_reportree_report.xlsx reportree_distance_matrix.tsv reportree_metadata.tsv; do
      if [[ -f "${F}" ]]; then
        cp "${F}" "${REPORTS_DIR}/"
      fi
    done
    python3 -m zipfile -c ~{out_prefix}_reportree_reports.zip "${REPORTS_DIR}"
  >>>
  output {
    String reportree_version = read_string("REPORTREE_VERSION")
    String reportree_docker = docker
    Int reportree_sample_count = read_int("SAMPLE_COUNT")
    Int reportree_samples_excluded = read_int("EXCLUDED_COUNT")
    # keep this file as previous_partitions of the next run (run on the full set of samples every time)
    File reportree_partitions = "~{out_prefix}_partitions.tsv"
    File reportree_metadata_w_partitions = "~{out_prefix}_metadata_w_partitions.tsv"
    File reportree_cluster_composition = "~{out_prefix}_clusterComposition.tsv"
    File? reportree_partitions_summary = "~{out_prefix}_partitions_summary.tsv"
    File? reportree_nomenclature_changes = "~{out_prefix}_nomenclature_changes.tsv"
    File? reportree_nomenclature_code_summary = "~{out_prefix}_nomenclature_code_summary.tsv"
    # final tree: load it in GrapeTree together with reportree_metadata_w_partitions
    File reportree_tree_nwk = "~{out_prefix}_tree.nwk"
    File reportree_log = "~{out_prefix}.log"
    # what was done in this run (inputs, method, thresholds, prefix, versions, counts)
    File reportree_run_info = "~{out_prefix}_run_info.tsv"
    String reportree_run_summary = read_string("RUN_SUMMARY")
    # all the files of the run in one zip, to send or archive
    File reportree_reports_zip = "~{out_prefix}_reportree_reports.zip"
    # all the tables in one Excel workbook (one sheet each, values kept as text), except the distance matrix
    File reportree_report_xlsx = "~{out_prefix}_reportree_report.xlsx"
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
