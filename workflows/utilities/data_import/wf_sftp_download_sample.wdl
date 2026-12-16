version 1.0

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
