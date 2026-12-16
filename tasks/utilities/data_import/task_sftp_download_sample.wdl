version 1.0

task sftp_download_sample {
  meta {
    description: "Downloads the R1 and R2 files of one sample from an SFTP server, from <remote_dir>/<run_name>/<run_name>_fastq"
  }

  parameter_meta {
    sample_name: "Sample name that must appear in the filename (e.g. BP1234)"
    run_name: "Run name; files are searched in <remote_dir>/<run_name>/<run_name>_fastq"
    sftp_host: "SFTP server hostname, without the 'sftp://' prefix"
    sftp_port: "SFTP port (default 22)"
    sftp_user: "SFTP username (can be an email address, but must not contain a comma)"
    sftp_password: "SFTP password"
    remote_dir: "Base remote directory containing the run folders (default '/')"
    before_delim: "Delimiter required before the sample name (default '_'); a filename starting with the sample name is also accepted"
    after_delim: "Delimiter required after the sample name (default '_')"
    r1_tag: "Text that must appear in the filename of the R1 file"
    r2_tag: "Text that must appear in the filename of the R2 file"
    max_start_delay_seconds: "Random delay before connecting, to avoid hitting the server with all samples at once"
    docker: "Docker image; if lftp is already installed in it, the install step is skipped"
    disk_size_gb: "Local disk size in GB; must be larger than R1 + R2"
  }

  input {
    String sample_name
    String run_name
    String sftp_host
    String sftp_user
    String sftp_password
    Int    sftp_port = 22
    String remote_dir = "/"
    String before_delim = "_"
    String after_delim = "_"
    String r1_tag = "_R1"
    String r2_tag = "_R2"
    Int    max_start_delay_seconds = 30
    String docker = "ubuntu:22.04"
    Int    disk_size_gb = 50
    Int    memory_gb = 2
    Int    cpu = 1
  }


  command<<<
  echo "hello"
  >>>


  output {
    File r1 = glob("r1/*")[0]
    File r2 = glob("r2/*")[0]
  }

  runtime {
    docker: docker
    memory: "~{memory_gb} GB"
    cpu: cpu
    disks: "local-disk ~{disk_size_gb} HDD"
    maxRetries: 2
  }
}
