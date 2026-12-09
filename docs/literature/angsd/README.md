# ANGSD for human male X-chromosome contamination

OmicsMatic can count bases on one human X chromosome and estimate nuclear DNA contamination using ANGSD's two historical methods. Method 1 uses all the observed bases. Method 2 draws a single nonmajor/major outcome per covered position. Each produces method-of-moments and maximum-likelihood estimates under the original and revised likelihoods. Values in the output are fractions. [ANGSD source](https://github.com/ANGSD/angsd/blob/fe3546fd4a8cb1f7462799b38b0aac620ca40fe0/misc/contamination.cpp)

## From a BAM to an estimate

The following commands use P002's thresholds and chromosome interval. Use the BAM's actual reference sequence name and a matching genome build and population frequency panel. The historical bundled panel uses CEU allele frequencies lifted to GRCh37. The P071 Shimao analysis has separate documented study settings. [Paper evidence](PAPERS.md)

~~~sh
java -jar omicsmatic-0.4.1.jar angsd counts \
    --revision 0.935 --bam male-human-hg19.bam --region X:5000000-154900000 \
    --min-mapq 30 --min-baseq 30 --out male-counts

java -jar omicsmatic-0.4.1.jar angsd estimate \
    --counts male-counts/counts.icnts.gz --hapmap HapMapChrX.gz \
    --seed 7 --threads 2 --out male-estimate
~~~

The count stream contains five little-endian 32-bit integers per record, comprising the one-based position and A, C, G and T depths. The estimator subtracts one from the stored position before matching the ANGSD panel. The default panel-site frequency range is 0.05 to 0.95. The historical spacing filter compares each SNP with the next eligible SNP and retains the final one. Within each retained window, the SNP and all eight adjacent bases must meet the depth thresholds (defaults 2 through 200). [Count implementation](https://github.com/ANGSD/angsd/blob/fe3546fd4a8cb1f7462799b38b0aac620ca40fe0/abcCounts.cpp) · [Estimator implementation](https://github.com/ANGSD/angsd/blob/fe3546fd4a8cb1f7462799b38b0aac620ca40fe0/misc/contamination.cpp)

Read **results.tsv** for both estimates and standard errors. **sites.tsv** lists every informative SNP, with the observed major base, original and sampled mismatch counts, and oriented frequency. Add **--write-counts true** for the underlying nine-position windows. **manifest.json** records the seed, input checksums, number of covered positions, eligible SNPs, informative windows and both mismatch rates. Seed 0 reproduces the source's clock-seeding convention.

The historical method-of-moments standard error uses the opposite likelihood's denominator and the original site count in its leave-one-out calculation. Method 2's point method of moments uses Method 1's flank mismatch rate. OmicsMatic preserves these choices. **--max-jackknife N** limits only the ML jackknife to the first N informative SNPs. The default uses all informative SNPs. **--skip-method1-ml true** suppresses only Method 1's ML statistics, following the original program.

## Validation

The final Java package matched all 144 reported estimates and standard errors across nine original-program profiles. The checks compared the coordinates and all four base depths for 16,254 accepted position records, and allele-frequency orientation for 1,806 nine-position windows. These totals include repeat runs on the same public human inputs under different settings. The profiles covered two ANGSD releases, a controlled mixture of reads, different seeds, transversion and depth filters, and full and limited jackknifes. The normal BAM-to-counts-to-estimate sequence also reproduced the reference-qualified count stream and all three result tables. [Aggregate estimator results](NATIVE-RESULTS.json) · [Package tests](PACKAGE.json)

An independent calculation reconstructed each retained window from the original per-base output. It checked all 36 method-of-moments estimates and all 34 requested maximum-likelihood estimates. The likelihood check solved the binomial score equation by bisection. [Independent verification](NATIVE-INDEPENDENT.json)

Seven count comparisons matched all 4,828,022 twenty-byte records against ANGSD, including 19,312,088 nucleotide counts. An independent SAMtools pileup matched 2,521,728 records across four configurations. [Count comparisons](COUNT-COMPARISON.json)

## Original runtime

Use **angsd original --help** for the release-pinned BAM-to-estimate and counts-to-estimate commands. The count operation accepts a release selector. The native statistical calculation uses the equations shared by 0.935 and 0.944. The original adapter keeps each release's actual output, including the single-worker uncertainty issue. Both native operations run without installing ANGSD. [Original runtime instructions](ORIGINAL.md)

## Warnings and required actions

- **Missing prerequisites (SKIP3).** Restore the named sample, population panel or external runtime and choose a fresh output directory. The native estimator accepts ANGSD binary counts, with ordinary gzip or BGZF compression, or as a raw binary stream.
- **Invalid data or options (FAIL2).** Inspect WARNINGS.md. Check input byte order, truncated records, read sorting, chromosome names, coordinate system, and depth or frequency limits.
- **No estimate.** Zero informative windows yield four rows of NaN and an explicit warning. Check the build, panel and depth around each putative SNP. A single informative window cannot provide a leave-one-out uncertainty estimate.
- **Signed estimates.** The unbounded historical estimators can return negative fractions or values outside the unit interval. Retain them when comparing a study with its historical output. Multiplying a finite fraction by 100 gives a percentage.
- **Higher-depth Method 1 fits.** The native coefficient matches the GNU libc 2.39 reference bit for bit for all 20,301 depth/error pairs from depth 0 through the default maximum of 200. With higher retained SNP depths, logarithm rounding can change the final digits of a maximum-likelihood jackknife. For a source-sensitive comparison, check the fit with `angsd original`, two or more workers and the same seed. [Packaged coefficient audit](LOG-BINOMIAL.json) · [GNU libc reference](https://github.com/bminor/glibc/blob/glibc-2.39/sysdeps/ieee754/dbl-64/e_lgamma_r.c)
- **Historical single-worker uncertainty.** The historical C++ single-worker ML jackknife passes an incorrect context to the optimizer. On measured human controls, the single-worker branch produced spuriously near-zero standard errors where the multi-worker calculation reported measurable uncertainty. For a source comparison, use the multithreaded estimator with at least two workers and a fixed seed. Java evaluates each replicate independently even if scheduled on one worker. [Original program](https://github.com/ANGSD/angsd/blob/fe3546fd4a8cb1f7462799b38b0aac620ca40fe0/misc/contamination.cpp)
