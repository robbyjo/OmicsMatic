version 1.0

import "tasks/broad/GermlineVariantDiscovery.wdl" as Broad

workflow WarpTask {
  input {
    File input_bam
    File input_bam_index
    File interval_list
    String vcf_basename
    File ref_dict
    File ref_fasta
    File ref_fasta_index
    Float? contamination
    Boolean make_gvcf
    Boolean make_bamout
    Int preemptible_tries
    Int hc_scatter
    Boolean run_dragen_mode_variant_calling = false
    Boolean use_dragen_hard_filtering = false
    Boolean use_spanning_event_genotyping = true
    File? dragstr_model
    String gatk_docker = "us.gcr.io/broad-gatk/gatk:4.2.2.0"
    Int memory_multiplier = 1
  }
  call Broad.HaplotypeCaller_GATK4_VCF as Run {
    input:
      input_bam = input_bam,
      input_bam_index = input_bam_index,
      interval_list = interval_list,
      vcf_basename = vcf_basename,
      ref_dict = ref_dict,
      ref_fasta = ref_fasta,
      ref_fasta_index = ref_fasta_index,
      contamination = contamination,
      make_gvcf = make_gvcf,
      make_bamout = make_bamout,
      preemptible_tries = preemptible_tries,
      hc_scatter = hc_scatter,
      run_dragen_mode_variant_calling = run_dragen_mode_variant_calling,
      use_dragen_hard_filtering = use_dragen_hard_filtering,
      use_spanning_event_genotyping = use_spanning_event_genotyping,
      dragstr_model = dragstr_model,
      gatk_docker = gatk_docker,
      memory_multiplier = memory_multiplier
  }
  output {
    File output_vcf = Run.output_vcf
    File output_vcf_index = Run.output_vcf_index
    File bamout = Run.bamout
  }
}
