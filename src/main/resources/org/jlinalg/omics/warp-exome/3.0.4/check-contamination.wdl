version 1.0

import "tasks/broad/BamProcessing.wdl" as Broad

workflow WarpTask {
  input {
    File input_bam
    File input_bam_index
    File contamination_sites_ud
    File contamination_sites_bed
    File contamination_sites_mu
    File ref_fasta
    File ref_fasta_index
    String output_prefix
    Int preemptible_tries
    Float contamination_underestimation_factor
    Boolean disable_sanity_check = false
  }
  call Broad.CheckContamination as Run {
    input:
      input_bam = input_bam,
      input_bam_index = input_bam_index,
      contamination_sites_ud = contamination_sites_ud,
      contamination_sites_bed = contamination_sites_bed,
      contamination_sites_mu = contamination_sites_mu,
      ref_fasta = ref_fasta,
      ref_fasta_index = ref_fasta_index,
      output_prefix = output_prefix,
      preemptible_tries = preemptible_tries,
      contamination_underestimation_factor = contamination_underestimation_factor,
      disable_sanity_check = disable_sanity_check
  }
  output {
    File selfSM = Run.selfSM
    Float contamination = Run.contamination
  }
}
