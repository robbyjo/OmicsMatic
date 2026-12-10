# ataqv cleanup and recovery

The completed Windows builds and four Linux verification stages were removed. The Windows build and three Linux stages recorded **8,738,922,496 bytes of additional free space** in their respective measurement intervals. The remaining Linux native comparison directory released **16,871,424 bytes of measured file allocation**. Its immediate whole-volume free-space reading was unavailable.

| Removed files | Space measured | Receipt |
| --- | ---: | --- |
| Windows compiler outputs, generated JAR, test reports, browser profile and five closed Gradle logs | 812,265,472 bytes free | [Windows build](CLEANUP-BUILD.json) |
| Linux TSS comparisons, temporary packages and synthetic controls | 516,050,944 bytes free | [TSS comparison](CLEANUP-TSS.json) |
| Original ataqv installation tests, upstream examples and viewer outputs | 112,009,216 bytes free | [Original runtime](ORIGINAL-CLEANUP.json) |
| Liver study scratch after verifying private retention and public references | 7,298,596,864 bytes free | [Study scratch](STUDY-CLEANUP.json) |
| Native alignment and peak test outputs | 16,871,424 bytes allocated | [Native comparison](CLEANUP-NATIVE.json) |

The existing 310 main-checkout changes, seven Git worktrees and unrelated P181 edit were preserved. The private study inputs, new QC values, manifest and restore instructions remain under `/home/joehanesr/omicsmatic-study-data/P187-ataqv` on the authorized host. The reference records provide exact GCS generations and checksums. [Study references](STUDY-REFERENCES.json) · [Original software references](ORIGINAL-REFERENCES.json)
