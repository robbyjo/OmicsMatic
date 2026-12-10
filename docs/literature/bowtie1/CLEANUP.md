# Bowtie 1 cleanup and recovery

After validation and publication, the four individually measured cleanups recovered **39,628,959,744 bytes (36.91 GiB)**. The receipts identify each removed path, its checks, and how to recover the inputs.

| Removed files | Measured free-space increase in bytes |
| --- | ---: |
| [Native index comparisons](CLEANUP-NATIVE.json) | 129,736,704 |
| [Upstream release qualification](ORIGINAL-CLEANUP.json) | 597,774,336 |
| [Complete worm sequencing run](STUDY-CLEANUP.json) | 38,093,180,928 |
| [Windows compilation, tests and browser check](CLEANUP-BUILD.json) | 808,267,776 |

**Measurement warning.** A fifth directory held the workflow package and temporary chromosome 22 controls. Removal and reference recovery were verified. An error writing its receipt lost the readings immediately before and after deletion. Its contribution is excluded from the total. [Workflow cleanup record](CLEANUP-WORKFLOW.json)

The original paper inputs and reusable software references have exact GCS generations, checksums and restore instructions. The published comparison tables, source and test fixtures remain available. The primary checkout retained all 310 pre-existing changes, and all seven worktrees were preserved. [Study inputs](STUDY-REFERENCES.json) · [Historical controls](HISTORICAL-REFERENCES.json) · [Upstream sources](ORIGINAL-REFERENCES.json)
