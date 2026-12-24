version 1.0

task list_bs_reads {
  input {
    String run_name
    String api_server
    String access_token
    String docker = "bioinfomoh/basespace-cli:1.6.2"
  }

  meta {
    volatile: true
  }

  command <<<
    set -euo pipefail

    run_name='~{run_name}'

    bs_cmd() {
      bs "$@" --api-server='~{api_server}' --access-token='~{access_token}' --retry -f csv
    }

    # Print the Id of every row whose Name (or ExperimentName) is exactly run_name
    matching_ids() {
      awk -F',' -v want="$run_name" '
        { gsub(/"|\r/, "") }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        !("Id" in col) || !("Name" in col) { exit 2 }
        $(col["Name"]) == want || (("ExperimentName" in col) && $(col["ExperimentName"]) == want) { print $(col["Id"]) }
      ' "$1"
    }

    : > datasets.csv.ids

    add_datasets() {   # $1 = --input-run or --project-id, $2 = id
      bs_cmd list dataset "$1=$2" > datasets.csv
      awk -F',' '
        { gsub(/"|\r/, "") }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        { print $(col["Id"]) "\t" $(col["Name"]) }
      ' datasets.csv >> datasets.csv.ids
    }

    bs_cmd list run > runs.csv
    run_ids=$(matching_ids runs.csv)

    if [[ -n "$run_ids" ]]; then
      for id in $run_ids; do add_datasets --input-run "$id"; done
    else
      echo "No run named '$run_name', searching projects..."
      bs_cmd list project > projects.csv
      project_ids=$(matching_ids projects.csv)
      if [[ -z "$project_ids" ]]; then
        echo "No BaseSpace run or project named '$run_name'" >&2
        exit 1
      fi
      for id in $project_ids; do add_datasets --project-id "$id"; done
    fi

    # raw_reads.tsv : dataset_name <TAB> file_name <TAB> size_bytes
    : > raw_reads.tsv
    sort -u datasets.csv.ids > datasets.uniq
    while IFS=$'\t' read -r dataset_id dataset_name; do
      bs_cmd dataset content -i "$dataset_id" -F Size -F Name < /dev/null > content.csv
      awk -F',' -v ds="$dataset_name" '
        { gsub(/"|\r/, "") }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        $(col["Name"]) ~ /\.fastq\.gz$/ { print ds "\t" $(col["Name"]) "\t" $(col["Size"]) }
      ' content.csv >> raw_reads.tsv
    done < datasets.uniq

    if [[ ! -s raw_reads.tsv ]]; then
      echo "No FASTQ file found for '$run_name'" >&2
      exit 1
    fi
  >>>

  output {
    File raw_reads = "raw_reads.tsv"
  }

  runtime {
    docker: docker
    memory: "4 GB"
    cpu: 2
    disks: "local-disk 20 HDD"
    preemptible: 1
  }
}

task build_table {
  input {
    File raw_reads
    String run_name
    String table_name
    String wgs_facility
    String platform
    String? wgs_sending_date
    String? run_date
    String? sample_prefix
    String docker = "python:3.11-slim"
  }

  command <<<
    set -euo pipefail

    export RAW='~{raw_reads}' RUN_NAME='~{run_name}' TABLE='~{table_name}'
    export FACILITY='~{wgs_facility}' PLATFORM='~{platform}'
    export SENDING_DATE='~{wgs_sending_date}' RUN_DATE='~{run_date}' PREFIX='~{sample_prefix}'

    python3 <<'PY'
    import csv, datetime as dt, os, re

    SPECIES = {
        "SH": "Salmonella", "SO": "Salmonella",
        "LC": "Listeria monocytogenes", "LF": "Listeria monocytogenes",
        "SG": "Shigella", "CA": "Campylobacter",
        "VIB": "Vibrio", "V": "Vibrio",
        "EC": "Escherichia coli", "F-EC": "Escherichia coli",
        "SA": "Staphylococcus aureus", "BP": "Bordetella pertussis",
        "ST": "Streptococcus", "SP": "Streptococcus pneumoniae",
        "LG": "Legionella pneumophila", "LW": "Legionella pneumophila",
        "CB": "Corynebacterium diphtheriae", "HI": "Haemophilus influenzae",
        "NM": "Neisseria meningitidis", "M": "Neisseria meningitidis",
    }
    KEYS = sorted(SPECIES, key=len, reverse=True)

    def find_species(name):
        parts = [p.upper() for p in name.split("_") if p]
        for strong in (True, False):
            for part in parts:
                for key in KEYS:
                    if not part.startswith(key):
                        continue
                    rest = part[len(key):]
                    if strong and not (rest[:1].isdigit() or rest[:1] == "-"):
                        continue
                    return SPECIES[key]
        return ""

    env = os.environ
    prefix = env["PREFIX"]
    warnings, samples = [], {}

    with open(env["RAW"]) as fh:
        for dataset, fname, size in csv.reader(fh, delimiter="\t"):
            read = re.search(r"_R([12])(?:_001)?\.fastq\.gz$", fname)
            if not read:
                continue  # index reads, etc.
            sample = re.sub(r"_L\d{3}$", "", dataset)  # merge per-lane datasets
            if sample.lower().startswith("undetermined") or not sample.startswith(prefix):
                continue
            reads = samples.setdefault(sample, {"R1": {}, "R2": {}})
            reads["R" + read.group(1)][fname] = int(size or 0)

    if not samples:
        raise SystemExit("No sample left (check sample_prefix)")

    name = env["TABLE"].strip() or "tmp"
    name = name if name.endswith("_id") else name + "_id"
    today = dt.date.today().isoformat()
    sending = env["SENDING_DATE"] or today
    run_date = env["RUN_DATE"] or today

    table, report, seen = [], [], set()
    for sample in sorted(samples):
        entity = re.sub(r"[^A-Za-z0-9_.\-]", "_", sample)
        if entity != sample:
            warnings.append(f"Entity id changed: '{sample}' -> '{entity}'")
        if entity in seen:
            raise SystemExit(f"Duplicate entity id: {entity}")
        seen.add(entity)

        species = find_species(sample)
        if not species:
            warnings.append(f"Species left empty: {sample}")
        table.append([entity, species, sample, env["RUN_NAME"], env["FACILITY"],
                      env["PLATFORM"], sending, run_date])

        row = [sample]
        for key in ("R1", "R2"):
            files = samples[sample][key]
            if not files:
                warnings.append(f"Missing {key}: {sample}")
            row += [";".join(sorted(files)), f"{sum(files.values()) / 1048576:.2f}"]
        report.append(row)

    def write(path, header, rows):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)

    write("seq_data_table.tsv",
          [f"entity:{name}", "species", "bs_samplename", "run_name",
           "wgs_facility", "platform", "wgs_sending_date", "run_date"], table)
    write("reads_report.tsv",
          ["sample", "r1_files", "r1_size_mb", "r2_files", "r2_size_mb"], report)

    with open("warnings.txt", "w") as fh:
        fh.write("\n".join(warnings) + "\n")
    with open("count.txt", "w") as fh:
        fh.write(str(len(table)))
    PY
  >>>

  output {
    File terra_table = "seq_data_table.tsv"
    File reads_report = "reads_report.tsv"
    File warnings_file = "warnings.txt"
    Int sample_count = read_int("count.txt")
  }

  runtime {
    docker: docker
    memory: "2 GB"
    cpu: 1
    disks: "local-disk 10 HDD"
    preemptible: 1
  }
}

task upload_table {
  input {
    File table_tsv
    String workspace_namespace
    String workspace_name
    String docker = "us-docker.pkg.dev/general-theiagen/broadinstitute/terra-tools:tqdm"
  }

  meta {
    volatile: true
  }

  command <<<
    set -euo pipefail
    python3 <<'PY'
    from firecloud import api as fapi

    r = fapi.upload_entities_tsv('~{workspace_namespace}', '~{workspace_name}',
                                 '~{table_tsv}', model="flexible")
    if r.status_code != 200:
        raise SystemExit(f"Upload failed ({r.status_code}): {r.text}")
    with open("status.txt", "w") as fh:
        fh.write("uploaded")
    PY
  >>>

  output {
    String status = read_string("status.txt")
  }

  runtime {
    docker: docker
    memory: "2 GB"
    cpu: 1
    disks: "local-disk 10 HDD"
  }
}
