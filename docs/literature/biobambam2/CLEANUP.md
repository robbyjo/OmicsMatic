# biobambam2 cleanup

Measured free space increased by **17,161,859,072 bytes (15.98 GiB)** across the Windows workstation and the authorized Linux host. The figures below sum the observed changes in each cleanup window. They include normal filesystem allocation and concurrent activity.

| Retired files | Measured increase in free bytes | Receipt |
| --- | ---: | --- |
| Windows build, browser profile and six terminated build-daemon logs | 819,281,920 | [Windows build](CLEANUP-BUILD.json) |
| Linux native clipping controls | 20,598,784 | [Native controls](CLEANUP-NATIVE.json) |
| Original software runtimes and regression fixtures | 776,622,080 | [Original runtimes](ORIGINAL-CLEANUP.json) |
| Mouse panel and independent human cell-line validation staging | 5,926,649,856 | [Study comparisons](STUDY-CLEANUP.json) |
| Full mouse genome index, archive-header and capture workflow staging | 9,618,706,432 | [Capture workflow](CLEANUP-WORKFLOW.json) |

The receipts identify the retired paths and document process, ownership and repository checks. The native comparison retains a compact private result and its ownership marker. All seven Git worktrees and the pre-existing changes in the main checkout were preserved.

Rebuild the project JAR from the recorded source commit. Restore the reference genome and BWA index using the exact-generation commands, then select the study inputs or original runtime for the analysis being repeated. [Build record](BUILD-FINAL.json) · [Genome restore](GENOME-REFERENCES.json) · [CRAM headers](ARCHIVE-REFERENCES.json) · [Mouse inputs](STUDY-REFERENCES.json) · [Strand-seq inputs](STUDY-STRANDSEQ-REFERENCES.json) · [Original runtime and controls](ORIGINAL-REFERENCES.json)
