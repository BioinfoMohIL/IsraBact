version 1.0

task sftp_fetcher_sample {
  meta {
    description: "Downloads the R1 and R2 files of one sample from <remote_dir>/<run_name>/<run_name>_fastq on an SFTP server. If several candidate files match (e.g. 2 lanes), the largest R1 is kept (with its matching R2) and all candidates are listed in an alt output. another_substring can be used to force a specific candidate (e.g. L008)."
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
    require_done_marker: "If true (default), the task fails unless <remote_dir>/<run_name>/<run_name>.done exists, i.e. the order upload is complete"
    another_substring: "Optional extra text that must also appear in the filename (e.g. L008 to pick another lane than the one chosen by default); empty = no extra filter"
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
    String another_substring = ""
    Boolean require_done_marker = true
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
    EXTRA='~{another_substring}'
    REQUIRE_DONE='~{require_done_marker}'

    # Everything that matters is written both to stderr and to this log file
    LOG=sftp_fetcher_sample_logs.txt
    ALT=sftp_fetcher_sample_alt.txt
    : > "$LOG"
    : > "$ALT"
    log() { echo "$*" | tee -a "$LOG" >&2; }

    # Empty folders so the glob outputs never point to a missing directory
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

    # Helper: bytes to MB with 2 decimals
    to_mb() { awk -v b="$1" 'BEGIN { printf "%.2f", b / 1048576 }'; }

    # 1) Build the run's fastq folder and list every file in it
    #    (directories end with '/', so they are dropped)
    BASE_DIR='~{remote_dir}'
    BASE_DIR="${BASE_DIR%/}"   # strip trailing slash ("/" becomes "")
    SEARCH_DIR="${BASE_DIR}/~{run_name}/~{run_name}_fastq"
    log "Sample: ${S} | searching in: ${SEARCH_DIR} | extra substring: '${EXTRA}'"

    # 0) The order is complete only when <run_name>.done exists in the run folder
    RUN_DIR="${BASE_DIR}/~{run_name}"
    DONE_NAME="~{run_name}.done"
    if [ "$REQUIRE_DONE" = "true" ]; then
      if ! run_lftp "cls -1 '${RUN_DIR}'" > run_dir_listing.txt 2>> "$LOG"; then
        log "ERROR: could not list '${RUN_DIR}' (wrong run_name or remote_dir?)"
        exit 1
      fi
      if ! grep -qE "(^|/)${DONE_NAME}\$" run_dir_listing.txt; then
        log "ERROR: run not ready, marker '${RUN_DIR}/${DONE_NAME}' not found (upload still in progress?)"
        exit 1
      fi
      log "Marker found: ${RUN_DIR}/${DONE_NAME}"
    else
      log "Done marker check skipped (require_done_marker = false)"
    fi

    if ! run_lftp "find '${SEARCH_DIR}'" > remote_listing.txt 2>> "$LOG"; then
      log "ERROR: could not list '${SEARCH_DIR}' (wrong run_name or remote_dir?)"
      exit 1
    fi
    grep -v '/$' remote_listing.txt > remote_files.txt || true

    # 2) Keep files containing <before><sample><after>, the read tag and the
    #    optional extra substring (plain text match).
    #    The 'before' delimiter is also prepended to the filename, so a name that
    #    starts directly with the sample name still matches.
    find_matches() {
      local tag="$1" path base
      while IFS= read -r path; do
        base="${path##*/}"
        if [[ "${BEFORE}${base}" == *"${BEFORE}${S}${AFTER}"* && "$base" == *"$tag"* ]]; then
          if [[ -z "$EXTRA" || "$base" == *"$EXTRA"* ]]; then
            echo "$path"
          fi
        fi
      done < remote_files.txt
    }
    mapfile -t R1_MATCHES < <(find_matches "$R1_TAG")
    mapfile -t R2_MATCHES < <(find_matches "$R2_TAG")
    N1=${#R1_MATCHES[@]}
    N2=${#R2_MATCHES[@]}

    # 3) Nothing found for one of the reads: real error, the task fails
    if [ "$N1" -eq 0 ] || [ "$N2" -eq 0 ]; then
      log "ERROR: no match for '${BEFORE}${S}${AFTER}' in '${SEARCH_DIR}' (found ${N1} R1 and ${N2} R2, extra substring '${EXTRA}')"
      exit 1
    fi

    # 4) Get the size (bytes) of every candidate in one lftp call
    declare -A SIZE
    CMD=""
    for p in "${R1_MATCHES[@]}" "${R2_MATCHES[@]}"; do
      CMD+="du -b '${p}'; "
    done
    CMD="${CMD%; }"
    if run_lftp "$CMD" > sizes.txt 2>> "$LOG"; then
      while read -r sz p; do
        if [[ "$sz" =~ ^[0-9]+$ ]]; then
          SIZE["$p"]="$sz"
        fi
      done < sizes.txt
    else
      log "WARNING: could not get file sizes, sizes are treated as 0"
    fi

    # 5) Choose: largest R1, then the R2 with the same name (R1 tag replaced by R2 tag)
    BEST1=""
    BEST_SIZE=-1
    for p in "${R1_MATCHES[@]}"; do
      s="${SIZE[$p]:-0}"
      if [ "$s" -gt "$BEST_SIZE" ]; then
        BEST1="$p"
        BEST_SIZE="$s"
      fi
    done

    B1="${BEST1##*/}"
    PARTNER="${BEST1%/*}/${B1/"$R1_TAG"/"$R2_TAG"}"
    BEST2=""
    for p in "${R2_MATCHES[@]}"; do
      if [ "$p" = "$PARTNER" ]; then
        BEST2="$p"
      fi
    done
    if [ -z "$BEST2" ]; then
      log "WARNING: no R2 with the same name as the chosen R1, taking the largest R2 instead"
      BEST_SIZE2=-1
      for p in "${R2_MATCHES[@]}"; do
        s="${SIZE[$p]:-0}"
        if [ "$s" -gt "$BEST_SIZE2" ]; then
          BEST2="$p"
          BEST_SIZE2="$s"
        fi
      done
    fi

    # 6) Write the list of all candidates (also useful when there is only one)
    {
      for p in "${R1_MATCHES[@]}"; do
        mark=""; [ "$p" = "$BEST1" ] && mark=" [SELECTED]"
        echo "R1 | ${p} | $(to_mb "${SIZE[$p]:-0}") MB${mark}"
      done
      for p in "${R2_MATCHES[@]}"; do
        mark=""; [ "$p" = "$BEST2" ] && mark=" [SELECTED]"
        echo "R2 | ${p} | $(to_mb "${SIZE[$p]:-0}") MB${mark}"
      done
    } > "$ALT"

    if [ "$N1" -gt 1 ] || [ "$N2" -gt 1 ]; then
      log "WARNING: several candidates for '${BEFORE}${S}${AFTER}' (${N1} R1, ${N2} R2). Largest R1 kept. Use another_substring to choose another one. Candidates:"
      cat "$ALT" | tee -a "$LOG" >&2
    fi

    # 7) Download the two chosen files
    log "Downloading R1: ${BEST1}"
    log "Downloading R2: ${BEST2}"
    run_lftp "get -O r1 '${BEST1}'; get -O r2 '${BEST2}'" >> "$LOG" 2>&1
    log "Download OK"
  >>>

  output {
    File   r1 = glob("r1/*")[0]
    File   r2 = glob("r2/*")[0]
    File   logs = "sftp_fetcher_sample_logs.txt"
    File   alt = "sftp_fetcher_sample_alt.txt"
  }

  runtime {
    docker: docker
    memory: "~{memory_gb} GB"
    cpu: cpu
    disks: "local-disk ~{disk_size_gb} HDD"
    maxRetries: 2
  }
}
