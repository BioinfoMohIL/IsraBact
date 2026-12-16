version 1.0

## Generic SFTP download of one sample's R1/R2 reads.
## Meant to be launched on a Terra data table (one row per sample):
## each row runs one task, and the outputs fill the read1 / read2 columns,
## plus the size in MB of each file.
##
## How files are found: the task lists all files in
## <remote_dir>/<run_name>/<run_name>_fastq on the server and keeps the
## ones whose filename contains <before_delim><sample_name><after_delim>
## (e.g. "_BP1234_") and the R1 / R2 tag. Plain text match, no regex.
## A filename that starts directly with the sample name is also accepted.
## The delimiters prevent partial matches such as BP1234 matching BP12345,
## or M1234 matching NM1234.
##
## No host, credentials or paths are hard-coded; everything is an input.
## Notes:
##  - Credentials are inputs, so they are visible in the run metadata to anyone
##    with access to the workspace. Use a temporary or revocable password.
##  - Do not use double quotes, $, backticks or backslashes in the password.
##  - The task fails if R1 or R2 does not match exactly one file (e.g. original
##    + rerun of the same sample); the error lists the candidates.
##  - Terra: add a run_name column to the data table and map it to this.run_name.

import '../../../tasks/utilities/data_import/task_sftp_download_sample.wdl' as sftp_download
import '../../../tasks/utilities/file_handling/task_get_file_size.wdl' as task_get_file_size

workflow wf_sftp_download_sample {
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
    String docker = "ubuntu:22.04"
  }

  call sftp_download.sftp_download_sample {
    input:
      sample_name = sample_name,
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

  call task_get_file_size.get_file_size {
    input:
      samplename = sample_name,
      read1 = sftp_download_sample.r1,
      read2 = sftp_download_sample.r2
  }

  output {
    File  read1 = sftp_download_sample.r1
    File  read2 = sftp_download_sample.r2
    Float read1_file_size_mb = get_file_size.fwd_file_size
    Float read2_file_size_mb = get_file_size.rev_file_size
  }
}
