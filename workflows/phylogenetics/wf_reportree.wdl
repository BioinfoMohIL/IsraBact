version 1.0

import "../../tasks/phylogenetic_inference/task_reportree.wdl" as reportree_wdl
import "../../tasks/task_versioning.wdl" as versioning

workflow reportree {
  meta {
    description: "Names and reports genetic clusters from a pairwise allele-distance matrix with ReporTree (hierarchical clustering at user-defined thresholds, stable cluster names across runs, hierarchical nomenclature code)."
  }
  input {
    File distance_matrix
    String set_name
    String thresholds
    String hc_method = "complete"
    File? previous_partitions
    Boolean nomenclature_code = true
    File? metadata_tsv
    Array[String]? samplenames
    Array[String]? collection_dates
    Array[String]? allele_calling_results
    String? columns_summary_report
    String cluster_prefix = ""
  }
  String run_description = "workflow=wf_reportree; set_name=~{set_name}; distance_matrix=~{distance_matrix}; hc_method=~{hc_method}; thresholds=~{thresholds}; previous_partitions=~{if defined(previous_partitions) then previous_partitions else "none"}; metadata_tsv=~{if defined(metadata_tsv) then metadata_tsv else "none"}; pass_filter=~{if defined(allele_calling_results) then "yes" else "no"}; nomenclature_code=~{nomenclature_code}"
  call reportree_wdl.reportree as reportree_task {
    input:
      distance_matrix = distance_matrix,
      prefix = set_name,
      thresholds = thresholds,
      hc_method = hc_method,
      previous_partitions = previous_partitions,
      nomenclature_code = nomenclature_code,
      metadata_tsv = metadata_tsv,
      samplenames = samplenames,
      collection_dates = collection_dates,
      allele_calling_results = allele_calling_results,
      columns_summary_report = columns_summary_report,
      cluster_prefix = cluster_prefix,
      run_description = run_description
  }
  call versioning.version_capture {
    input:
  }
  output {
    String reportree_wf_analysis_date = version_capture.date
    String reportree_version = reportree_task.reportree_version
    String reportree_docker = reportree_task.reportree_docker
    Int reportree_sample_count = reportree_task.reportree_sample_count
    Int reportree_samples_excluded = reportree_task.reportree_samples_excluded
    File reportree_partitions = reportree_task.reportree_partitions
    File reportree_metadata_w_partitions = reportree_task.reportree_metadata_w_partitions
    File reportree_cluster_composition = reportree_task.reportree_cluster_composition
    File? reportree_partitions_summary = reportree_task.reportree_partitions_summary
    File? reportree_nomenclature_changes = reportree_task.reportree_nomenclature_changes
    File? reportree_nomenclature_code_summary = reportree_task.reportree_nomenclature_code_summary
    File reportree_tree_nwk = reportree_task.reportree_tree_nwk
    File reportree_reports_zip = reportree_task.reportree_reports_zip
    File reportree_report_xlsx = reportree_task.reportree_report_xlsx
    File reportree_log = reportree_task.reportree_log
    File reportree_run_info = reportree_task.reportree_run_info
    String reportree_run_summary = reportree_task.reportree_run_summary
    File reportree_input_distance_matrix = reportree_task.reportree_input_distance_matrix
    File reportree_input_metadata = reportree_task.reportree_input_metadata
  }
}
