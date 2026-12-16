version 1.0

## Generic SFTP download workflow
##
## Downloads files from any SFTP server and returns them as workflow outputs,
## so that Terra stores them in the workspace bucket (and in the data table
## when the workflow is launched on a table row).
##
## No host, credentials or paths are hard-coded: everything is provided
## as inputs in the Terra workflow configuration.
##
## Notes:
##  - Credentials are workflow inputs, so they are visible in the run metadata
##    to anyone with access to the workspace. Use a temporary or revocable password.
##  - Files from all remote subfolders are flattened into a single output list.
##    If two files share the same name, only the first one is kept (a warning is printed).
##  - The task fails on purpose if no file is downloaded (empty server or filter with no match).

task sftp_download_all
 {
  meta {
    description: "Downloads files from an SFTP server with lftp and flattens them into one directory"
  }

  parameter_meta {
    sftp_host: "SFTP server hostname, without the 'sftp://' prefix (e.g. my.server.com)"
    sftp_port: "SFTP port (default 22)"
    sftp_user: "SFTP username (can be an email address)"
    sftp_password: "SFTP password"
    remote_dir: "Remote directory to download from (default: server root '/'); subfolders are included"
    include_glob: "Optional filename filter (e.g. '*.fastq.gz'); if not set, all files are downloaded"
    parallel: "Number of parallel file transfers"
    disk_size_gb: "Local disk size in GB; must be larger than the total size of the files"
    docker: "Docker image; if lftp is already installed in it, the install step is skipped"
    memory_gb: "Memory in GB"
    cpu: "Number of CPUs"
  }

  input {
    String sftp_host
    Int    sftp_port = 22
    String sftp_user
    String sftp_password
    String remote_dir = "/"
    String? include_glob
    Int    parallel = 4
    Int    disk_size_gb = 100
    String docker = "ubuntu:22.04"
    Int    memory_gb = 4
    Int    cpu = 2
  }

  # Build the optional filter argument for lftp (empty string if no filter is given)
  String filter = if defined(include_glob) then "--include-glob '~{include_glob}'" else ""

  command <<<
    set -euo pipefail

    # Install lftp only if it is not already available in the Docker image
    if ! command -v lftp > /dev/null 2>&1; then
      apt-get update -qq && apt-get install -y -qq lftp > /dev/null
    fi

    mkdir -p downloads out

    # Recursive download (mirror) with retries and a timeout.
    # Credentials are passed directly to lftp: avoid " $ ` \ in the password.
    lftp -u "~{sftp_user},~{sftp_password}" "sftp://~{sftp_host}:~{sftp_port}" -e "
      set sftp:auto-confirm yes;
      set net:max-retries 3;
      set net:timeout 30;
      mirror --parallel=~{parallel} ~{filter} '~{remote_dir}' downloads;
      bye"

    # Flatten all subfolders into a single directory (out/)
    N_BEFORE=$(find downloads -type f | wc -l)
    find downloads -type f -exec mv -n {} out/ \;
    N_AFTER=$(find out -type f | wc -l)

    # Fail with a clear message if nothing was downloaded
    if [ "$N_AFTER" -eq 0 ]; then
      echo "ERROR: no file downloaded (empty server or filter matching nothing)" >&2
      exit 1
    fi

    # Warn if files with the same name were skipped during flattening
    if [ "$N_BEFORE" -ne "$N_AFTER" ]; then
      echo "WARNING: $((N_BEFORE - N_AFTER)) file(s) skipped because of duplicate names" >&2
    fi

    # Human-readable listing of what was downloaded
    ls -lh out > listing.txt
  >>>

  output {
    Array[File] files = glob("out/*")
    File listing = "listing.txt"
  }

  runtime {
    docker: docker
    memory: "~{memory_gb} GB"
    cpu: cpu
    disks: "local-disk ~{disk_size_gb} HDD"
  }
}
