# MetaBAT2 genome binning and contig coverage

MetaBAT2 uses contig composition and, when supplied, abundance across samples to group contigs into candidate genomes. P037 used version 2.12.1 alongside MaxBin2 and combined their candidates with DAS Tool. P054 used the same release to calculate per-contig coverage and bin environmental assemblies. [P037](https://doi.org/10.1038/s41586-023-06838-3) · [P054](https://doi.org/10.1038/s41586-025-09794-2) · [Study comparisons](PAPERS.md)

| Starting input | Command | Output |
| --- | --- | --- |
| Coordinate-sorted BAMs for the same assembly | `metabat2 depth` | Native JGI-format depth table with the per-library mean and sample variance |
| Depth table and bin FASTAs | `metabat2 bin-depths` | Native total length, weighted mean depth and weighted population SD per bin |
| Coordinate-sorted BAMs and the historical runtime | `metabat2 depth-original` | Original 2.12.1 JGI depth table |
| Assembly and optional contig depth table | `metabat2 bin-original` | Bins and contig membership from the original 2.12.1 executable |

Build with `./gradlew executableJar` or `gradlew.bat executableJar` on Windows. Run `java -jar build/cli/omicsmatic-0.4.1.jar metabat2 --help` for the public commands. Each analysis uses a new output directory. [Native operations](NATIVE.md) · [Historical runtime and adapters](ADAPTER.md)

**Warnings and recovery.** Read `analysis-status.json` and any `WARNINGS.md` in the result directory. Exit 3 identifies an unavailable input or historical runtime. Restore the listed file or install the pinned runtime and rerun in a new directory. Exit 2 identifies invalid inputs or a failed analysis. Check the reported dictionary, coordinates, options or original runtime log. When a binning run yields zero bins, examine its cluster membership and qualifying contigs. Original sample-level coverage is needed to reproduce coverage-guided historical bins.
