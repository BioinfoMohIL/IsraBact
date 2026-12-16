version 1.0

task sftp_fetcher_sample {
  meta {
    description: "Downloads the R1 and R2 files of one sample from <remote_dir>/<run_name>/<run_name>_fastq on an SFTP server. If several candidate files match (e.g. 2 lanes), nothing is downloaded, the task does not fail, and the log explains why."
  }

  parameter_meta {
    samplename: "Sample name that must appear in the filename (e.g. BP1234)"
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
    String samplename
    String run_name
    String sftp_host
    Int    sftp_port = 22
    String sftp_user
    String sftp_password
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

    S='~{samplename}'
    BEFORE='~{before_delim}'
    AFTER='~{after_delim}'
    R1_TAG='~{r1_tag}'
    R2_TAG='~{r2_tag}'

    # Everything that matters is written both to stderr and to this log file
    LOG=sftp_fetcher_sample.log
    : > "$LOG"
    log() { echo "$*" | tee -a "$LOG" >&2; }

    # Empty folders so the outputs are simply empty when nothing is downloaded
    mkdir -p r1 r2

    # Random delay so that many parallel samples do not connect at the same second
    sleep $(( RANDOM % (~{max_start_delay_seconds} + 1) ))

    # Install lftp only if it is not already available in the Docker image
    if ! command -v lftp > /dev/null 2>&1; then
      apt-get update -qq >> "$LOG" 2>&1
      apt-get install -y -qq lftp >> "$LOG" 2>&1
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
    log "Sample: ${S} | searching in: ${SEARCH_DIR}"

    if ! run_lftp "find '${SEARCH_DIR}'" > remote_listing.txt 2>> "$LOG"; then
      log "ERROR: could not list '${SEARCH_DIR}' (wrong run_name or remote_dir?)"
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
    N1=${#R1_MATCHES[@]}
    N2=${#R2_MATCHES[@]}

    # 3a) Nothing found for one of the reads: real error, the task fails
    if [ "$N1" -eq 0 ] || [ "$N2" -eq 0 ]; then
      log "ERROR: no match for '${BEFORE}${S}${AFTER}' in '${SEARCH_DIR}' (found ${N1} R1 and ${N2} R2)"
      exit 1
    fi

    # 3b) Several candidates: do NOT fail and do NOT download, just report in the log
    if [ "$N1" -gt 1 ] || [ "$N2" -gt 1 ]; then
      log "WARNING: ambiguous match for '${BEFORE}${S}${AFTER}' in '${SEARCH_DIR}', found ${N1} R1 and ${N2} R2. Nothing was downloaded."
      log "R1 candidates: ${R1_MATCHES[*]}"
      log "R2 candidates: ${R2_MATCHES[*]}"
      exit 0
    fi

    # 4) Exactly one R1 and one R2: download them
    log "Downloading R1: ${R1_MATCHES[0]}"
    log "Downloading R2: ${R2_MATCHES[0]}"
    run_lftp "get -O r1 '${R1_MATCHES[0]}'; get -O r2 '${R2_MATCHES[0]}'" >> "$LOG" 2>&1
    log "Download OK"
  >>>

  output {
    Array[File] r1_files = glob("r1/*")
    Array[File] r2_files = glob("r2/*")
    String logs = read_string("sftp_fetcher_sample.log")
  }

  runtime {
    docker: docker
    memory: "~{memory_gb} GB"
    cpu: cpu
    disks: "local-disk ~{disk_size_gb} HDD"
    maxRetries: 2
  }
}
