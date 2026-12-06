version 1.0

import "tasks/broad/Utilities.wdl" as Broad

workflow WarpTask {
  input {
    File interval_list
    Int scatter_count
    Int break_bands_at_multiples_of
  }
  call Broad.ScatterIntervalList as Run {
    input:
      interval_list = interval_list,
      scatter_count = scatter_count,
      break_bands_at_multiples_of = break_bands_at_multiples_of
  }
  output {
    Array[File] out = Run.out
    Int interval_count = Run.interval_count
  }
}
