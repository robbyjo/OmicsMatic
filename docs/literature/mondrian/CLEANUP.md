# Mondrian feature cleanup

After the study, software controls and catalog reached GitHub main, cleanup removed the feature’s five temporary work areas. Measured free space increased by **34,112,970,752 bytes (31.77 GiB)** across the Windows workstation and Linux results host.

| Removed work area | Measured increase in free bytes |
|---|---:|
| Windows Gradle build, project-local cache and temporary logs | 803,692,544 |
| Linux native qualification outputs | 247,365,632 |
| Linux original software, unpacked images and workflow controls | 26,140,381,184 |
| Linux study and alignment scratch | 6,390,718,464 |
| Linux BAM-range audit and temporary executable copies | 530,812,928 |

The Windows build contained 16,961 files in 1,195 directories. It held the isolated Gradle outputs, local project cache, build initialization script and two validation logs. A fresh checkout can rebuild the executable with the Gradle `executableJar` task. The Linux BAM audit removed two build artifacts, the four downloaded ranges, one samtools comparison and two sets of Java validation outputs after full archive readback. Measured free space on the shared Linux filesystem also reflects concurrent activity. [Native cleanup](CLEANUP-NATIVE.json) · [Original runtime cleanup](UPSTREAM-CLEANUP.json) · [Study cleanup](STUDY-CLEANUP.json)

Twelve study and alignment reference generations remain available. The original breakpoint inputs have their own source and restoration records. The P011 cell crosswalk, breakpoint records and BAM cell comparisons have separately verified archives. The private restoration notes record exact locations and checksums. Source, shared dependencies, active worktrees and original study data were preserved. The primary checkout retained every pre-existing local status entry. [Study references](STUDY-REFERENCES.json) · [Crosswalk](STUDY-ARCHIVE.json) · [Breakpoint records](NATIVE-STUDY-ARCHIVE.json) · [BAM cell comparisons](BAM-ARCHIVE.json) · [Original workflow](UPSTREAM.md)
