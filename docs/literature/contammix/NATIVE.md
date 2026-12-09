# Native mitochondrial contamination estimates

Supply one individual's mitochondrial reads aligned to that individual's consensus, and a multiple FASTA alignment containing the consensus and potential contaminating human mitochondrial genomes. All aligned FASTA sequences must have the same length. SAM and BAM can be coordinate-sorted or unsorted. An extraction may retain a whole-genome header when all admitted mapped reads come from the same mitochondrial contig.

```text
java -jar omicsmatic.jar contammix counts --bam mitochondrial.bam --alignment panel.fa --out mt-counts
java -jar omicsmatic.jar contammix estimate --mn mt-counts/counts.mn --chains 3 --iterations 50000 --seed 11 --out mt-estimate
```

Read `WARNINGS.md` and `analysis-status.json` in each output directory. Each manifest records input and output hashes and settings. Use a new output directory for each run.

## Counts

The first mapped read passing the mapping-quality filter identifies the consensus by reference name. Use `--consensus ID` when the SAM and FASTA identifiers differ. Verify the ungapped sequence and coordinate system before using an override. The consensus appears first, followed by the other genomes in FASTA order. The manifest records the genome identifiers. Original pipe-delimited accession normalization applies.

`counts.mn` contains a read identifier and one match/mismatch pair per genome. A read spanning several polymorphisms contributes a single joint pattern. The final line gives `#error:`, the error proportion rounded to four decimals, and the number of callable fixed bases. A read spanning only fixed positions can contribute to this denominator even though it has no M/N row. Reads touching masked positions can have identical M/N counts across genomes.

Mapping and base-quality cutoffs default to 30. Both are inclusive. The unmapped flag excludes a read. Mapped duplicates, secondary and supplementary records, and overlapping mates retain their source behavior. The SAM sequence is already in alignment orientation. Soft clips consume query sequence. Insertions or deletions discard the read. Low-quality query bases are masked. Panel ambiguity masks every non-gap genome at that column. A post-trim overlap with any panel gap discards the read. `--trim-bases N` trims aligned query bases from each end. Overlapping trims follow Perl splice semantics and generate a warning.

`--transversions-only true` restricts M/N to biallelic transversions. The error denominator still uses all eligible fixed observations. `metrics.tsv` records filtered read counts and fixed-site totals. Reads extending partly beyond the consensus are discarded and counted. Fully out-of-bounds starts, mixed mapped contigs and skipped-reference or extended CIGAR operations stop analysis. Extract the mitochondrial alignment and supply M for aligned bases. Records with absent qualities and optional SAM fields retain their bases with a warning. With both qualities and optional fields absent, Perl masking depends on the text line ending. Supply observed qualities or explicitly set `--min-baseq 0`.

## Estimation and uncertainty

The likelihood of read i given genome j is (1 − e)^Mᵢⱼ × e^Nᵢⱼ. A zero error becomes 0.000001. An error above 0.15 stops estimation. The CLI flags a missing fixed-site denominator or identical likelihoods across genomes. An empty read set skips estimation.

Each Gibbs step samples one latent genome for each read, weighted by its likelihood and current genome proportion. The authentic proportion has a uniform prior and Beta conditional posterior. The contaminant proportions have a symmetric Dirichlet prior with concentration `--alpha` per genome, default 0.1, and are scaled to sum to one minus authenticity. The initial state is a symmetric Dirichlet draw across all genomes. Java uses a serial R-profile Mersenne-Twister stream with default seed 1. Set the same seed and run the original with one worker when comparing trajectories.

`trace.tsv` records chain, iteration, authentic proportion and log likelihood before each update. Add `--record-all true` to include each unconditional contaminant proportion in panel order. `summary.tsv` gives the common estimated burn-in and the first chain's Gaussian density mode and 2.5% and 97.5% quantiles. Contamination is one minus authenticity, so interval endpoints reverse. Density uses the R 4.4+ grid convention. Brooks–Gelman point and upper 95% potential scale reduction factors use all chains and coda's default half-chain window. Missing crossings discard one initial draw with a warning. Too few samples, absent between-chain diagnostics and an upper factor above 1.1 are flagged. Inspect convergence before using any interval.

contamMix 1.0-10 and 1.0-11 share the upstream count, likelihood and Gibbs routines. The CLI also supports the configured original runtime through `contammix original --help`. A historical study replay requires its specific consensus, read preparation, panel and settings. [contamMix source](https://github.com/plfjohnson/contamMix/tree/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b)
