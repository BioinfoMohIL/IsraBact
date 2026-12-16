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


  command <<<
    set -euo pipefail

    S='~{sample_name}'
    BEFORE='~{before_delim}'
    AFTER='~{after_delim}'
    R1_TAG='~{r1_tag}'
    R2_TAG='~{r2_tag}'

    # Random delay so that many parallel samples do not connect at the same second
    sleep $(( RANDOM % (~{max_start_delay_seconds} + 1) ))

    # Install lftp only if it is not already available in the Docker image
    if ! command -v lftp > /dev/null 2>&1; then
      apt-get update -qq && apt-get install -y -qq lftp > /dev/null
    fi

    # Helper: run one lftp command string on the server (with retries and timeout)
    run_lftp() {
      lftp -u "~{sftp_user},~{sftp_password}" "sftp://~{sftp_host}:~{sftp_port}" -e "
        set sftp:auto-confirm yes;
        set net:max-retries 5;
        set net:reconnect-interval-base 10;
        set net:timeout 30;
        $1;
        bye"
    }

    # 1) Build the run's fastq folder and list every file in it
    #    (directories end with '/', so they are dropped)
    BASE_DIR='~{remote_dir}'
    BASE_DIR="${BASE_DIR%/}"   # strip trailing slash ("/" becomes "")
    SEARCH_DIR="${BASE_DIR}/~{run_name}/~{run_name}_fastq"
    echo "Searching in: ${SEARCH_DIR}" >&2

    if ! run_lftp "find '${SEARCH_DIR}'" > remote_listing.txt; then
      echo "ERROR: could not list '${SEARCH_DIR}' (wrong run_name or remote_dir?)" >&2
      exit 1
    fi
    grep -v '/$' remote_listing.txt > remote_files.txt || true

    # 2) Keep files containing <before><sample><after> and the read tag (plain text match).
    #    The 'before' delimiter is also prepended to the filename, so a name that
    #    starts directly with the sample name still matches.
    find_matches() {
      local tag="$1" path base
      while IFS= read -r path; do
        base="${path##*/}"
        if [[ "${BEFORE}${base}" == *"${BEFORE}${S}${AFTER}"* && "$base" == *"$tag"* ]]; then
          echo "$path"
        fi
      done < remote_files.txt
    }
    mapfile -t R1_MATCHES < <(find_matches "$R1_TAG")
    mapfile -t R2_MATCHES < <(find_matches "$R2_TAG")

    # 3) Fail clearly unless exactly one file was found for each read
    if [ "${#R1_MATCHES[@]}" -ne 1 ] || [ "${#R2_MATCHES[@]}" -ne 1 ]; then
      echo "ERROR: expected exactly 1 R1 and 1 R2 for '${BEFORE}${S}${AFTER}' in '${SEARCH_DIR}', found ${#R1_MATCHES[@]} R1 and ${#R2_MATCHES[@]} R2" >&2
      echo "R1 candidates: ${R1_MATCHES[*]:-none}" >&2
      echo "R2 candidates: ${R2_MATCHES[*]:-none}" >&2
      exit 1
    fi

    # 4) Download the two files
    mkdir -p r1 r2
    run_lftp "get -O r1 '${R1_MATCHES[0]}'; get -O r2 '${R2_MATCHES[0]}'"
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
