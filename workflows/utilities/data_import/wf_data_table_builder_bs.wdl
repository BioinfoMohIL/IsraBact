version 1.0

import "../../../tasks/utilities/data_import/task_data_table_builder_bs.wdl" as data_table_builder

workflow wf_data_table_builder_bs {
  input {
    String run_name              # BaseSpace run name, experiment name or project name
    String api_server
    String access_token
    String table_name = "tmp"
    String wgs_facility = "MOH-JLM"
    String platform = "NextSeq_2000"
    String? wgs_sending_date     # yyyy-mm-dd, default: today (UTC)
    String? run_date             # yyyy-mm-dd, default: today (UTC)
    String? sample_prefix        # keep only samples starting with this prefix

    # Fill both to upload the table straight into the workspace
    String? workspace_namespace
    String? workspace_name
  }

  call data_table_builder.list_bs_reads {
    input:
      run_name = run_name,
      api_server = api_server,
      access_token = access_token
  }

  call data_table_builder.build_table {
    input:
      raw_reads = list_bs_reads.raw_reads,
      run_name = run_name,
      table_name = table_name,
      wgs_facility = wgs_facility,
      platform = platform,
      wgs_sending_date = wgs_sending_date,
      run_date = run_date,
      sample_prefix = sample_prefix
  }

  if (defined(workspace_namespace) && defined(workspace_name)) {
    call data_table_builder.upload_table {
      input:
        table_tsv = build_table.terra_table,
        workspace_namespace = select_first([workspace_namespace]),
        workspace_name = select_first([workspace_name])
    }
  }

  output {
    File seq_data_table = build_table.terra_table
    File seq_data_reads_report = build_table.reads_report
    File seq_data_warnings = build_table.warnings_file
    Int seq_data_sample_count = build_table.sample_count
    String? seq_data_upload_status = upload_table.status
  }
}
