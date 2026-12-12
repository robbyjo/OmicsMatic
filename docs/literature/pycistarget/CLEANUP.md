# pycisTarget cleanup and recovery

After the scientific results and the 250-paper catalog reached GitHub main, cleanup recovered **20,310,978,560 bytes (18.92 GiB)** across the Windows workstation and Linux analysis host. Each row measures available space immediately before and after removal on its filesystem.

| Removed files | Increase in available bytes |
| --- | ---: |
| Windows qualification build, project-local Gradle cache and four logs | 808,210,432 |
| Windows study downloads and audit copies | 434,176 |
| Linux native DEM comparisons and controls | 14,872,576 |
| Linux original runtime, package caches and installer-owned interpreter link | 1,951,559,680 |
| Linux study score projections, region files and reference working copies | 16,718,082,048 |
| Linux executable copies and three mapping runs | 817,819,648 |

The Windows qualification directory contained 16,991 files in 1,200 directories. Its top-level entries were `gradle`, `project-cache`, `init.gradle`, `map-tests.log`, `native-integrated.log`, `final-integrated.log` and `shared-regions-integrated.log`. The separate study download area held six reproducible files. Eligible paths, process references, nested worktrees and reparse points were checked before removal. The committed sources and Gradle `executableJar` task can rebuild the CLI.

On Linux the mapping stage contained three JAR copies, the three mapping run directories, and their validation scripts and receipts. All six scientific mapping tables in each run matched the retained archive by SHA-256. The native DEM stage held 162 temporary files. The original runtime stage included one installer-owned interpreter link. The study stage held 106 files and the reference working copies. The study custodian retains exact private paths and per-stage deletion receipts. [Native cleanup](CLEANUP-NATIVE.json) · [Original runtime cleanup](ORIGINAL-CLEANUP.json)

Four reusable references have fully reread, generation-pinned GCS copies. The original donor inputs remain available. Eight archived original analyses, four native statistics tables and the complete mapping archive passed member-by-member readback. Private restoration notes contain the exact locations. The seven worktrees, the primary checkout’s 310 existing status entries and the unrelated edit in the publication checkout were preserved. [Reference generations](STUDY-REFERENCES.json) · [Original result archives](ORIGINAL-ARCHIVE.json) · [Native DEM archive](DEM-STUDY-ARCHIVE.json) · [Mapping archive](MAP-ARCHIVE.json)
