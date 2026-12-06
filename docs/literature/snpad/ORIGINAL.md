# Original snpAD 0.3.11 on the Vindija benchmark

The direct C++ programs and the packaged original commands produced identical calls across 99,479 read-bearing positions in Vindija 33.19. This control covers a 100-kb interval of chromosome 21, the chromosome used in the original method paper. It tests the released binaries, their numerical fit and the adapter independently of the P025 and P045 study analyses. [Method paper](https://doi.org/10.1093/bioinformatics/bty507) · [Complete comparison](ORIGINAL-COMPARISON.json)

## Published genotypes and the new fit

The control used all 59,016 released alignments overlapping GRCh37 chromosome 21 positions 20,000,001 through 20,100,000. The original converter retained 2,887,760 observations from bases with Phred quality 30 through 100 and alignments with mapping quality at least 25. It assigned 31 strand-oriented error classes from the first 15 positions at each end and the read interior. The joint fit estimated ten genotype priors and 496 error probabilities. Direct and packaged runs matched every fitted value. [Alignments](https://cdna.eva.mpg.de/neandertal/Vindija/bam/Pruefer_etal_2017/Vindija33.19/) · [GRCh37 reference](ORIGINAL-REFERENCES.json)

| Comparison with the historical deposited callset | Result |
|---|---:|
| Published sites in the interval | 68,859 |
| Matching reference, unordered diploid genotype and depth | 68,859 |
| Matching heterozygous genotypes | 56 of 56 |
| Additional sites in the regional reconstruction | 30,620 |
| Identical genotype quality | 15 of 68,859 |
| Absolute difference in genotype quality, median and maximum | 7 and 91 Phred |
| Identical full ten-genotype posterior vectors | 0 of 68,859 |

The published calls use the author's 35-mer mappability restriction and historical model estimates. The reconstruction pools read groups and fits its own parameters on the complete local interval. Agreement measures reproducibility of the historical genotype at shared sites. The quality and posterior comparisons show the effect of comparing different fits. The publication provides no independent truth labels for measuring sensitivity or specificity here. [Publication calling and filtering notes](https://cdna.eva.mpg.de/neandertal/Vindija/VCF/README) · [Original deposited calls](https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/)

## Other original operations

Two disjoint sets of genuine read groups covered the same 8,000 positions. The source join produced 249,946 observations, exactly matching the combined library counts. The fast transition/transversion fit and the reference-bias fit each matched all ten source priors and 128 error cells. The reference-bias estimate matched as well. Six priors in the fast fit reached zero. Calling from such a fit requires an explicit, scientifically justified replacement for zero priors or a fit with more information. The main 100-kb fit estimated positive probabilities for all ten genotypes.

The packaged default VCF, likelihood VCF and log-posterior VCF each matched the corresponding direct source output byte for byte. The last two modes also exercised a specified reference bias of 0.13. A single-pass fit initialized from the full error matrix produced identical priors and a visible warning that errors had not been re-estimated. [Operation-by-operation results](ORIGINAL-COMPARISON.json)

The original join compares integer positions alone. Joining two chromosomes that share a position silently combines observations. The packaged command checks chromosome, ordering and reference agreement before invoking it. On Linux the upstream caller emits an unsigned integer sentinel for an all-impossible posterior, and the estimator can terminate with SIGSEGV when asked for a fitted error file in single-pass mode. The adapter reports invalid posterior calls as an error and writes priors only for the single-pass fit. The missing-runtime case reports the prerequisite separately. [Original diagnostics](ORIGINAL-DIAGNOSTICS.json)

## Restore and repeat

The author archive has SHA-256 `9f068b5bfccd5f10b579d57ef56336e60e504b8304564d8808e9ca7b5802d371`. The release filename, compiled header and three version-reporting executables identify 0.3.11. The archive's `VERSION` file says `0.3.11rc1`, and its README and change history still name 0.3.5. The release manifest pins all 45 files. The README grants GPLv3 for snpAD and the converter directory contains its MIT notice. The source downloader verifies the HARICA/GÉANT intermediate against the existing system trust store and verifies the archive digest. [Author distribution](https://bioinf.eva.mpg.de/snpAD/) · [Runtime and versions](ORIGINAL-RUNTIME.json)

On Ubuntu 24.04 x86-64, install the build prerequisites `g++`, `libbamtools-dev`, `libnlopt-dev`, `libpopt0` and `zlib1g-dev`. The installer downloads the two pinned development-header packages into the temporary build directory and compiles the unmodified original sources. Replaying the regional benchmark also requires Python 3.11 or later with tarfile extraction-filter support, samtools, tabix and the OmicsMatic JAR. Use fresh directories for the build, data and results.

```sh
python3 tools/literature/snpad/original_source.py snpAD-0.3.11.tar.gz
python3 tools/literature/snpad/original_runtime.py snpAD-0.3.11.tar.gz build-snpad runtime-snpad
python3 tools/literature/snpad/original_vindija.py refs vindija
python3 tools/literature/snpad/original_compare.py --jar omicsmatic.jar \
  --runtime runtime-snpad --inputs vindija --work comparison --receipt comparison.json
python3 tools/literature/snpad/original_diagnostics.py omicsmatic.jar runtime-snpad diagnostics diagnostics.json
```

The reference receipt supplies a generation-specific restoration command for the original Ensembl chromosome FASTA archive. The input script reads the indexed public alignment and VCF by interval. The public numerical receipts contain aggregate results. Per-position data and model outputs are retained on the authorized analysis host. [Reference generation and full readback](ORIGINAL-REFERENCES.json) · [Author data-use statement](https://cdna.eva.mpg.de/neandertal/Vindija/README)
