version 1.0

task fetch_bs {
  input {
    String sample_name
    String basespace_sample_id
    String basespace_collection_id
    String basespace_access_token
    String basespace_api_url = "https://api.basespace.illumina.com"

    Boolean validate_paired_end = false
    Boolean group_by_lane = false
    Boolean use_latest_dataset = false

    Int memory = 8
    Int cpu = 2
    Int disk_size = 250

    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/bioforklift:0.5.4"
  }
  meta {
    # added so that call caching is always turned off
    volatile: true
  }
  command <<<
    set -euo pipefail

    python3 <<CODE
    from bioforklift.basespace import BaseSpace
    from bioforklift.basespace.basespace_dataset_operations import (
        filter_dataset_types,
        match_datasets_by_sample,
        read1_files,
        read2_files,
    )

    # convert boolean WDL inputs to pythonic type bool
    validate_paired_end = "~{validate_paired_end}" == "true"
    group_by_lane = "~{group_by_lane}" == "true"
    use_latest_dataset = "~{use_latest_dataset}" == "true"

    bs = BaseSpace(
        access_token="~{basespace_access_token}",
        basespace_api_url="~{basespace_api_url}"
    )

    bs.fetch_sample_fastqs(
        collection_id="~{basespace_collection_id}",
        samples=["~{basespace_sample_id}"],
        priority="runs",
        validate_paired_end=validate_paired_end,
        group_by_lane=group_by_lane,
        use_latest_dataset=use_latest_dataset,
    )

    # File sizes as reported by BaseSpace, using the same dataset selection as the download
    collection = bs.methods.resolve_collection_id("~{basespace_collection_id}", priority="runs")
    datasets = match_datasets_by_sample(
        sample="~{basespace_sample_id}".strip(),
        ds_items=filter_dataset_types(bs.methods.get_datasets(collection), ["common.fastq"]),
        group_by_lane=group_by_lane,
        use_latest_dataset=use_latest_dataset,
    )
    files = [f for ds in datasets for f in bs.methods.get_dataset_files(ds)]

    for path, reads in (("bs_R1_size.txt", read1_files(files)), ("bs_R2_size.txt", read2_files(files))):
        with open(path, "w") as out:
            out.write(f"{sum(f.size or 0 for f in reads) / 1048576:.2f}")
    CODE

    # Cannot rename the concatenated FASTQs if they have the same name
    if [[ "~{basespace_sample_id}" != "~{sample_name}" ]]; then
        mv "~{basespace_sample_id}_R1.fastq.gz" "~{sample_name}_R1.fastq.gz"
        if [[ -f "~{basespace_sample_id}_R2.fastq.gz" ]]; then
            mv "~{basespace_sample_id}_R2.fastq.gz" "~{sample_name}_R2.fastq.gz"
        fi
    fi

    # Size in MB of the files actually on disk (0 if there is no file)
    size_mb() {
        if [[ -f "$1" ]]; then
            awk -v b="$(stat -c%s "$1")" 'BEGIN { printf "%.2f", b / 1048576 }'
        else
            echo "0"
        fi
    }
    size_mb "~{sample_name}_R1.fastq.gz" > R1_size.txt
    size_mb "~{sample_name}_R2.fastq.gz" > R2_size.txt
  >>>
  output {
    File read1 = "~{sample_name}_R1.fastq.gz"
    File? read2 = "~{sample_name}_R2.fastq.gz"
    Float fwd_file_size = read_float("R1_size.txt")
    Float rev_file_size = read_float("R2_size.txt")
    Float bs_fwd_file_size = read_float("bs_R1_size.txt")
    Float bs_rev_file_size = read_float("bs_R2_size.txt")
    File basespace_log = "bioforklift.log"
  }
  runtime {
    docker: docker
    memory: "~{memory} GB"
    cpu: cpu
    disks: "local-disk ~{disk_size} SSD"
    disk: disk_size + " GB"
    preemptible: 1
  }
}
