version 1.0

import "wf_allele_clustering.wdl" as allele_clustering_wf
import "wf_reportree.wdl" as reportree_wf
import "../../tasks/task_versioning.wdl" as versioning

workflow clustering_and_report {
  meta {
    description: "PulseNet 2.0 allele clustering (distance matrix + tree) from TheiaProk allele calling JSONs, followed by ReporTree to define, name and report genetic clusters. Run it on the complete set of samples each time."
  }
  input {
    # TheiaProk allele calling results,
    Array[File] allele_jsons  # One per sample (e.g. this.tmps.allele_calling_core_json)
    String set_name           # Used as prefix of the output files
    String thresholds         # ReporTree thresholds (allele differences, inclusive): "10" or "5,10,20" (one column of clusters per threshold) or with ranges "2-10,20"
    Array[String]? allele_calling_results  # e.g. this.tmps.allele_calling_result: only the samples with PASS are clustered (all samples if empty)
    
    # Allele clustering (PulseNet 2.0 trees)
    String tree_building_algorithm = "minimum_spanning"     
    String distance_algorithm = "absolute_allele_differences"
    
    # ReporTree
    String hc_method = "complete"   # single, complete, average, weighted, centroid, median or ward
    File? previous_partitions
    Boolean nomenclature_code = true
    File? metadata_tsv
    Array[String]? samplenames
    Array[String]? collection_dates
    String? columns_summary_report
  }

  # keep only the samples whose allele calling result is PASS
  if (defined(allele_calling_results)) {
    scatter (sample_json in zip(allele_jsons, select_first([allele_calling_results]))) {
      if (sample_json.right == "PASS") {
        File passing_json = sample_json.left
      }
    }
  }
  Array[File] jsons_to_cluster = if defined(allele_calling_results) then select_all(select_first([passing_json])) else allele_jsons

  call allele_clustering_wf.allele_clustering as allele_clustering_workflow {
    input:
      allele_jsons = jsons_to_cluster,
      tree_building_algorithm = tree_building_algorithm,
      distance_algorithm = distance_algorithm,
      tree_name = set_name
  }
  call reportree_wf.reportree as reportree_workflow {
    input:
      distance_matrix = allele_clustering_workflow.allele_clustering_distance_matrix,
      set_name = set_name,
      thresholds = thresholds,
      hc_method = hc_method,
      previous_partitions = previous_partitions,
      nomenclature_code = nomenclature_code,
      metadata_tsv = metadata_tsv,
      samplenames = samplenames,
      collection_dates = collection_dates,
      columns_summary_report = columns_summary_report
  }
  call versioning.version_capture {
    input:
  }

  output {
    String clustering_and_report_wf_version = "1.0.0"
    String clustering_and_report_wf_analysis_date = version_capture.date
    
    Int allele_calling_samples_submitted = length(allele_jsons)
    Int allele_calling_samples_clustered = length(jsons_to_cluster)

    # allele clustering
    File concatenated_allele_jsons = allele_clustering_workflow.concatenated_allele_jsons
    File allele_clustering_distance_matrix = allele_clustering_workflow.allele_clustering_distance_matrix
    File allele_clustering_tree = allele_clustering_workflow.allele_clustering_tree
    String allele_clustering_version = allele_clustering_workflow.allele_clustering_wf_version
    
    # reportree
    String reportree_version = reportree_workflow.reportree_version
    String reportree_docker = reportree_workflow.reportree_docker
    Int reportree_sample_count = reportree_workflow.reportree_sample_count
    File reportree_partitions = reportree_workflow.reportree_partitions
    File reportree_metadata_w_partitions = reportree_workflow.reportree_metadata_w_partitions
    File reportree_cluster_composition = reportree_workflow.reportree_cluster_composition
    File? reportree_partitions_summary = reportree_workflow.reportree_partitions_summary
    File? reportree_nomenclature_changes = reportree_workflow.reportree_nomenclature_changes
    File? reportree_nomenclature_code_summary = reportree_workflow.reportree_nomenclature_code_summary
    File? reportree_dendrogram = reportree_workflow.reportree_dendrogram
    File reportree_log = reportree_workflow.reportree_log
    File reportree_input_distance_matrix = reportree_workflow.reportree_input_distance_matrix
    File reportree_input_metadata = reportree_workflow.reportree_input_metadata
  }
}
