version 1.0

import "../../../tasks/utilities/file_handling/task_zip_reads.wdl" as zip_task

workflow wf_zip_reads {
  input {
    Array[File] read1
    Array[File] read2
    String zip_name = "reads_archive"
  }

  call zip_task.zip_reads {
    input:
      read1 = read1,
      read2 = read2,
      zip_name = zip_name
  }

  output {
    File  zipped_dir = zip_reads.zipped_dir
    Int   n_files    = zip_reads.n_files
    Int   size_bytes = zip_reads.size_bytes
    Float size_mb    = zip_reads.size_mb
  }
}