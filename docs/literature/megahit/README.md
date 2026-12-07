# MEGAHIT assembly and contig processing

P037 reports MEGAHIT 1.1.4 for separate within-participant coassemblies. P054 reports 1.2.9 for assembling Danish environmental samples and publishes its example workflow. [P037](https://doi.org/10.1038/s41586-023-06838-3) · [P054](https://doi.org/10.1038/s41586-025-09794-2) · [Paper comparisons](PAPERS.md)

| Input | Command | Result |
| --- | --- | --- |
| One or more read libraries | `megahit assemble-original` | The chosen historical MEGAHIT release assembles reads into contigs |
| Saved original intermediate directory and last k | `megahit finalize` | Native Java performs the original final merge and minimum-length filter |
| Ordered FASTA or FASTQ file list | `megahit filter-contigs` | Native Java writes retained sequences and release-specific assembly statistics |
| Ordered FASTA or FASTQ file list | `megahit read-stat` | Native Java counts sequences, bases and lengths |

Build from source with `./gradlew executableJar` or `gradlew.bat executableJar` on Windows. Run `java -jar build/cli/omicsmatic-0.4.1.jar megahit --help` for command syntax. [Native guide](NATIVE.md) · [Original runtime and assembly guide](ADAPTER.md)

**Version warning.** The official Linux archive labeled 1.1.4 reports `v1.1.3`. The tagged source hardcodes that banner. Upstream also has a later branch with the same name as the tag. Use the checksum-pinned release package for comparisons. The 1.1.4 paper does not report an executable checksum. [Tagged source](https://github.com/voutcn/megahit/tree/b70d24b8d719af9161e5329005bc41111110dc18) · [Release assets](https://github.com/voutcn/megahit/releases/tag/v1.1.4) · [Runtime evidence](ORIGINAL.md)

**Warnings and recovery.** Read `analysis-status.json` and any `WARNINGS.md` in the result directory. A missing runtime or input yields exit 3. Restore the specified dependency or data. Exit 2 identifies invalid options, incompatible libraries or a failed runtime. Inspect the warning and original log and rerun in a new directory. Native counts on a truncated FASTQ retain the historical complete prefix and warn that the total is incomplete. Repair the FASTQ before using those counts.
