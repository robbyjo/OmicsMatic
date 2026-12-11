# Melanoma spatial study cleanup

After publishing the commands and validating the study outputs, the workstation and Linux host recovered a measured **11,795,910,656 bytes** of free space. The Linux measurements were taken sequentially. Each receipt lists the removed paths, the preservation checks and the before-and-after readings.

| Location and removed material | Measured increase in free space | Receipt |
|---|---:|---|
| Windows build, test and browser outputs and four task-owned Gradle logs | 857,419,776 bytes | [Workstation](CLEANUP-BUILD.json) |
| Linux graph and neighborhood calculations | 876,191,744 bytes | [imcRtools](CLEANUP-IMCRTOOLS.json) |
| Linux image rendering and comparison scratch | 269,656,064 bytes | [cytomapper](CYTOMAPPER-CLEANUP.json) |
| Linux R environments, source checkouts, caches and original-package controls | 4,324,130,816 bytes | [Original runtimes](ORIGINAL-CLEANUP.json) |
| Linux copies of study inputs, native measurement intermediates, temporary JARs and pixel tools | 5,468,512,256 bytes | [Study workspace](CLEANUP-STUDY-HOST.json) |

The five published study inputs have generation-pinned GCS restore commands and complete checksums. The scientific results remain available through member-verified private archives. The public aggregate marker and group tables are in the repository. [Restore the inputs](STUDY-REFERENCES.json) · [Group comparisons](STUDY-ARCHIVE.json) · [Cell-marker measurements](STUDY-MARKER-ARCHIVE.json) · [Neighborhood assignments](IMCRTOOLS-STUDY-ARCHIVE.json) · [Study figures](CYTOMAPPER-ARCHIVE.json)
