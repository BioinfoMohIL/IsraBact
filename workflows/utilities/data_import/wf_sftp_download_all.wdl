version 1.0


workflow wf_sftp_download_all {
  meta {
    description: "Generic SFTP download: fetches files from any SFTP server into the Terra workspace"
  }

  input {
    String sftp_host
    String sftp_user
    String sftp_password
    Int    sftp_port = 22
    String remote_dir = "/"
    String? include_glob
    Int    disk_size_gb = 100
    String docker = "ubuntu:22.04"
  }

  call sftp_download {
    input:
      sftp_host = sftp_host,
      sftp_port = sftp_port,
      sftp_user = sftp_user,
      sftp_password = sftp_password,
      remote_dir = remote_dir,
      include_glob = include_glob,
      disk_size_gb = disk_size_gb,
      docker = docker
  }

  output {
    Array[File] files = sftp_download.files
    File listing = sftp_download.listing
  }
}