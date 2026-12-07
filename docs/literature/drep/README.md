# Genome dereplication with dRep 2.6.2

dRep groups similar assemblies and selects a representative genome from each secondary cluster. P037 used 99% secondary average nucleotide identity (ANI) to dereplicate metagenome-assembled genomes. P054 used 95% secondary ANI and 40% minimum alignment coverage for its environmental genome catalog. Both papers reported version 2.6.2. [P037](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764277/) · [P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) · [Study comparisons](PAPERS.md)

| Starting input | OmicsMatic command | Main output |
| --- | --- | --- |
| FASTA paths | `drep genome-info` | Assembly length and historical dRep N50 |
| Genome quality and assembly statistics | `drep filter` | Genomes passing the length, completeness and contamination thresholds |
| Original Mash comparison table | `drep primary-clusters` | Primary cluster assignments |
| Original directed ANI and coverage table | `drep secondary-clusters` | Secondary cluster assignments |
| Secondary clusters and genome quality | `drep choose` | Score per genome and representative per cluster |
| FASTA paths and installed original runtime | `drep compare-original` | Mash, ANI and cluster tables from the original release |
| FASTA paths, quality data or a configured upstream quality runtime | `drep dereplicate-original` | Original tables, scores, figures and representative FASTAs |

Build from current source with `./gradlew executableJar` (`gradlew.bat executableJar` on Windows). Run `java -jar build/cli/omicsmatic-0.4.1.jar drep --help` to see the available operations. The five native commands run with the JAR alone. The original workflows use a separately installed dRep and the dependencies required by the chosen comparison or quality method. [Native commands](NATIVE.md) · [Original installation and commands](ADAPTER.md)

**Warnings and recovery.** Check `analysis-status.json` and any `WARNINGS.md` in the output directory. Exit 3 identifies a missing input or unavailable runtime. Restore the named input or install the reported dependency before rerunning in a new directory. Exit 2 identifies invalid tables or arguments, or a source run that did not produce its required outputs. External runs also retain `runtime.log`. Exact ties in representative scores depend on the input order. Omitting quality can change the winner. [Verified original examples](ORIGINAL.md) · [Diagnostic cases](ADAPTER-DIAGNOSTICS.json)
