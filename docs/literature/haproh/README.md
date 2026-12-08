# hapROH for human autosomal runs of homozygosity

Two cataloged Nature studies used hapROH on ancient human genomes. The Ranis and Zlatý kůň study used segment lengths to estimate recent effective population size. The Shimao study summarized segment counts and lengths across four thresholds to characterize relatedness between parents. [Ranis and Zlatý kůň](https://doi.org/10.1038/s41586-024-08420-x) · [Shimao](https://doi.org/10.1038/s41586-025-09799-x) · [hapROH source](https://github.com/hringbauer/hapROH/tree/v0.70)

## Run a chromosome

`haproh infer` implements the scaled hapROH copying model in Java. Supply a text or SNP-major packed EIGENSTRAT trio, the phased HDF5 reference for the same chromosome and assembly, and the corresponding tab-delimited sample metadata. The reference contains `calldata/GT`, `samples`, and `variants/POS`, `MAP`, `REF` and `ALT`. The metadata columns are `sample`, `pop` and `super_pop` and must follow the HDF5 sample order. The example selects the 64 reference individuals and phase seed used for one of the validation cases.

```sh
java -jar omicsmatic-0.4.1.jar haproh infer --target Levant_ChL --iid I1178 --chrom 20 \
    --reference all1240/chr20.hdf5 --meta all1240/meta_df_all.csv --n-ref 64 --seed 19 --out roh-chr20
```

The default uses both phased haplotypes from each of the first 2,504 reference individuals, sampled alleles for heterozygous targets, and seed 0. To select the first target haplotype deterministically, set `--random-allele false`. Use the same target preparation, seed, reference composition and chromosome order when comparing programs. Missing target genotypes are removed. Direct or swapped REF/ALT alleles must match at more than 90% of intersecting positions. In the diploid reference mode, a haplotype with a missing call at any retained locus is removed throughout that chromosome.

For previously harmonized data, replace the target, reference and metadata options with `--panel ALIGNED.tsv.gz`. Supply one ordered row per called marker with `pos` in base pairs, `map` in Morgans, `ref`, `alt`, `target` and `haplotypes`. The last column is a contiguous string of 0/1 reference alleles in the same haplotype order in every row. With `--mode haploid`, target is 0 or 1. With `--mode diploid`, it is the 0, 1 or 2 ALT allele count. With `--mode readcounts`, supply `ref_count` and `alt_count` in place of `target`. EIGENSTRAT in read-count mode supplies its two called alleles as observations. For measured sequencing depth use the count columns.

| Output | Meaning |
| --- | --- |
| `markers.tsv` | Position, map, full-precision posterior probability of the background state and its complement, the ROH probability |
| `posterior0.csv`, `map.csv`, `pos.csv` | One value per marker in upstream output precision. These vectors are the inputs to the segment caller. |
| `roh.csv` | Called runs with zero-based half-open marker indices, inclusive endpoint coordinates, lengths in Morgans, sample and chromosome |
| `manifest.yaml`, `analysis-status.json` | Effective parameters, input/output hashes, marker and reference counts, total log likelihood and run status |

## Other operations

- `haproh original` runs the authors’ Python/Cython implementation with a locally available Python environment. Run `haproh original --help` for its input formats, dependency instructions and low-memory option. [Original runtime setup](ORIGINAL.md) · [Upstream release](https://pypi.org/project/hapROH/0.70/)
- `haproh segments` calls intervals from existing posterior, map and position vectors. The default multi-chromosome profile uses a posterior ROH probability greater than 0.999 and reports intervals longer than 4 cM after gap merging. A chromosome-only upstream analysis can use a different final length threshold.
- `haproh summarize` calculates counts, cumulative lengths and length classes from supplied intervals. Include an empty interval table for each successfully analyzed person with zero calls. Add `--plot true` for the observed sample profiles and the eight upstream scenarios for parental relatedness and population size.
- `haproh population-size` fits the source likelihood to specified ROH lengths. The search grid is in units of twice the effective population size. Keep sample completeness, minimum covered sites and the fitting length range with every study estimate.

## What was verified

On chromosome 22 the Java and upstream programs agreed at every saved marker posterior for a Ranis individual (7,454 sites, one called segment) and a Shimao individual (13,168 sites, no called segments). Both used the full 5,008 phased reference haplotypes. The diploid genotype model and the read-count model each agreed at every one of the 7,454 Ranis sites in a separate 64-reference-person comparison. Those read counts represent the two called alleles per EIGENSTRAT genotype. These are chromosome-level implementation checks on the deposited genotypes.

The upstream caller was also rerun across all 22 autosomes for seven individuals. For the five Shimao genomes, the original deposited genotypes reproduced all 45 published summaries within 0.000001 cM using more than 50 SNPs per cM. The two Ranis-study genomes in the alternate release reproduced one of eight plotted length classes within 2 cM. [Paper data, comparisons and limitations](PAPERS.md) · [Primary study verification](STUDY-PRIMARY.json)

In the authors' independent ancient Levant vignette, both input paths reproduced the original saved posteriors and endpoints. I1178 had a 23.490897 cM segment with 64 reference individuals and a 26.098901 cM segment with all 2,504 reference individuals. I0644 had zero called segments on the comparison chromosome. The results illustrate why the reference sample count belongs with every reported interval. [Validation metrics](NATIVE-RESULTS.json) · [Postprocessing and population-size comparisons](METHOD-COMPARISON.json)

## Warnings and required actions

**SKIP3** means a required file or runtime is unavailable. Restore the named input or configure the original Python environment, then retry in a new output directory. **FAIL2** means the calculation or input validation failed. Inspect `WARNINGS.md`, check genome assembly, allele orientation, reference sample order and map units, then rerun. A completed analysis with zero called intervals is a valid scientific result. Each chromosome and original run needs a fresh output directory.
