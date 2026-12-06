version 1.0

import "tasks/broad/BamProcessing.wdl" as Broad

workflow WarpTask {
  input {
    String bait_set_name
    File target_interval_list
    File contamination_sites_ud
    File contamination_sites_bed
    File contamination_sites_mu
    Int preemptible_tries
  }
  call Broad.GenerateSubsettedContaminationResources as Run {
    input:
      bait_set_name = bait_set_name,
      target_interval_list = target_interval_list,
      contamination_sites_ud = contamination_sites_ud,
      contamination_sites_bed = contamination_sites_bed,
      contamination_sites_mu = contamination_sites_mu,
      preemptible_tries = preemptible_tries
  }
  output {
    File subsetted_contamination_ud = Run.subsetted_contamination_ud
    File subsetted_contamination_bed = Run.subsetted_contamination_bed
    File subsetted_contamination_mu = Run.subsetted_contamination_mu
  }
}
