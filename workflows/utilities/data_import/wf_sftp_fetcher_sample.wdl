version 1.0

## Generic SFTP download of one sample's R1/R2 reads.
## Meant to be launched on a Terra data table (one row per sample):
## each row runs one task, and the outputs fill the read1 / read2 columns,
## plus the size in MB of each file and a log.
##
## How files are found: the task lists all files in
## <remote_dir>/<run_name>/<run_name>_fastq on the server and keeps the
## ones whose filename contains <before_delim><samplename><after_delim>
## (e.g. "_BP1234_") and the R1 / R2 tag. Plain text match, no regex.
## A filename that starts directly with the sample name is also accepted.
##
## Behaviour:
##  - exactly 1 R1 and 1 R2 found: downloaded, read1 / read2 / sizes are filled.
##  - several candidates (e.g. 2 lanes or original + rerun): no failure, nothing
##    is downloaded, read1 / read2 / sizes stay empty, and
##    sftp_fetcher_sample_logs lists the candidates.
##  - no match at all, or the folder cannot be listed: the task fails.
##
## Notes:
##  - Credentials are inputs, so they are visible in the run metadata to anyone
##    with access to the workspace. Use a temporary or revocable password.
##  - Do not use double quotes, $, backticks or backslashes in the password.
##  - Terra: map samplename to this.<id column> and run_name to this.run_name.

import '../../../tasks/utilities/data_import/task_sftp_fetcher_sample.wdl' as sftp_download
import '../../../tasks/utilities/file_handling/task_get_file_size.wdl' as task_get_file_size

workflow wf_sftp_fetcher_sample {
  input {
    String samplename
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
    String docker = "ubuntu:22.04"
  }

  call sftp_download.sftp_fetcher_sample {
    input:
      samplename = samplename,
      run_name = run_name,
      sftp_host = sftp_host,
      sftp_port = sftp_port,
      sftp_user = sftp_user,
      sftp_password = sftp_password,
      remote_dir = remote_dir,
      before_delim = before_delim,
      after_delim = after_delim,
      r1_tag = r1_tag,
      r2_tag = r2_tag,
      docker = docker
  }

  Boolean found = length(sftp_fetcher_sample.r1_files) == 1 && length(sftp_fetcher_sample.r2_files) == 1

  if (found) {
    File r1_selected = sftp_fetcher_sample.r1_files[0]
    File r2_selected = sftp_fetcher_sample.r2_files[0]

    call task_get_file_size.get_file_size {
      input:
        samplename = samplename,
        read1 = r1_selected,
        read2 = r2_selected
    }
  }

  output {
    File?  read1 = r1_selected
    File?  read2 = r2_selected
    Float? read1_file_size_mb = get_file_size.fwd_file_size
    Float? read2_file_size_mb = get_file_size.rev_file_size
    String sftp_fetcher_sample_logs = sftp_fetcher_sample.logs
  }
}
