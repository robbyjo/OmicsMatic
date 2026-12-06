version 1.0

import "tasks/broad/GermlineVariantDiscovery.wdl" as Broad

workflow WarpTask {
  input {
    Array[File] input_vcfs
    Array[File] input_vcfs_indexes
    String output_vcf_name
    Int preemptible_tries
  }
  call Broad.MergeVCFs as Run {
    input:
      input_vcfs = input_vcfs,
      input_vcfs_indexes = input_vcfs_indexes,
      output_vcf_name = output_vcf_name,
      preemptible_tries = preemptible_tries
  }
  output {
    File output_vcf = Run.output_vcf
    File output_vcf_index = Run.output_vcf_index
  }
}
