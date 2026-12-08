version 1.0

task zip_reads {
  input {
    Array[File] read1
    Array[File] read2
    String zip_name = "reads_archive"
    String docker = "python:3.11-slim"
    Int cpu = 2
    Int memory_gb = 4
    Int disk_size = 200
  }

  command <<<
    set -euo pipefail

    mkdir ~{zip_name}

    for f in ~{sep=' ' read1} ~{sep=' ' read2}; do
      cp "$f" ~{zip_name}/
    done

    # nombre de fichiers copiés
    ls ~{zip_name} | wc -l > n_files.txt

    # zip du dossier (récursif)
    python3 -m zipfile -c ~{zip_name}.zip ~{zip_name}

    # poids du zip
    stat -c%s ~{zip_name}.zip > size_bytes.txt
    awk '{printf "%.2f", $1/1024/1024}' size_bytes.txt > size_mb.txt
  >>>

  output {
    File  zipped_dir = "~{zip_name}.zip"
    Int   n_files    = read_int("n_files.txt")
    Int   size_bytes = read_int("size_bytes.txt")
    Float size_mb    = read_float("size_mb.txt")
  }

  runtime {
    docker: docker
    cpu: cpu
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_size} SSD"
    preemptible: 1
  }
}