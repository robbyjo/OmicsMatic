# FitHiChIP cleanup

The five cleanup operations increased measured free space by **17,500,667,904 bytes (17.50 GB)**. Each Linux stage was measured separately. The Windows measurement covers both affected volumes.

| Released files | Measured free-space increase (bytes) | Receipt |
|---|---:|---|
| Native score and merge controls on Linux | 192,106,496 | [Details](CLEANUP-NATIVE.json) |
| Original FitHiChIP installation and controls on Linux | 6,914,686,976 | [Details](ORIGINAL-CLEANUP.json) |
| Mouse study validation on Linux | 8,479,223,808 | [Details](STUDY-CLEANUP.json) |
| Coverage comparison and qualification JARs on Linux | 1,095,180,288 | [Details](CLEANUP-COVERAGE.json) |
| Local build, tests, browser profile and daemon logs on Windows | 819,470,336 | [Details](CLEANUP-BUILD.json) |

Rebuild the application from the published Gradle sources. To reproduce the comparisons, restore the exact reference generations and verify their SHA-256 values before running the documented commands. [Original runtime and human reference records](ORIGINAL-REFERENCES.json) · [Human chromosome 16 table](NATIVE-REFERENCE.json) · [Mouse contact maps and peak tracks](STUDY-REFERENCES.json) · [Study commands](PAPERS.md)

The primary checkout’s 310 pre-existing changes, the seven registered worktree paths and the separate P181 result were preserved. Shared Gradle dependencies remain available for future builds.
