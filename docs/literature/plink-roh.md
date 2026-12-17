# Runs of homozygosity on autosomal hard calls

Use `plink-tools --task roh` to detect runs and calculate their total length per person. This Java command reads an existing PLINK 1 binary dataset. No PLINK installation is required for the analysis.

```sh
java -jar omicsmatic.jar plink-tools --task roh --bfile data/autosomes --out runs
```

Supply the common prefix of a variant-major BED, six-column BIM and six-column FAM file. Use sorted chromosomes 1 through 22, positive strictly increasing base positions within each chromosome and unique FID/IID pairs. The scan includes **every sample** in the dataset. Prepare the panel before scanning. Do not use pseudohaploid calls in a diploid analysis. Panel density, missingness and population sampling affect which runs pass.

## Read these files first

**Check WARNINGS.md and analysis-status.json before using any table.** Use a fresh output directory for every run.

* **SKIP3** means a required file could not be opened. Restore readable matching BED, BIM and FAM files. Skip dependent analyses until the scan succeeds.
* **FAIL2** means validation or execution failed. Correct the named problem. If the frequency filter removed every marker, review founder calls, the panel and the requested threshold. No partial segment table is admitted.
* **NO_RESULT** means a valid scan found zero qualifying segments. Check the number of retained markers, chromosomes shorter than a full window, and the chosen thresholds. Zero detected runs cannot establish absence of autozygosity.

The command writes three tab-separated tables. The manifest records hashes of all input files, the scan settings, the marker counts and a recipe digest when applicable.

| File | Interpretation |
| --- | --- |
| `segments.tsv` | Each row represents one sample and run. BP is inclusive. DENSITY is kb per marker. NSNP counts every retained marker in the interval. HOM, HET and MISSING sum to NSNP. PHOM and PHET both use NSNP as denominator. Rows follow the scan as runs end. |
| `samples.tsv` | Every FID/IID in FAM order has a segment count, total kb, mean kb and total Mb. For NSEG equal to zero, total length is zero and the undefined mean is NA. PLINK prints a zero placeholder for this mean. |
| `markers.tsv` | Every retained marker in BIM order has a count of samples with a run covering it. This combines all phenotypes. Use chromosome and position to distinguish repeated marker names. |

## Parameters and algorithm

Options below follow [PLINK 1.9's unextended scan](https://www.cog-genomics.org/plink/1.9/ibd#homozyg). The same keys without the leading dashes can be passed as string values in an `--options-file` JSON object along with `"task":"roh"`. Command-line options take precedence.

| Option | Default | Rule |
| --- | --- | --- |
| `--maf` | off | Retain sites meeting a specified minor allele frequency in (0, 0.5] among called founders. Both parental IDs must be 0 for founder status. |
| `--homozyg-window-snp` | 50 | Number of consecutive retained markers in a complete window, at least two. |
| `--homozyg-window-het` | 1 | Maximum heterozygous calls per passing window. |
| `--homozyg-window-missing` | 5 | Maximum missing calls per passing window. |
| `--homozyg-window-threshold` | 0.05 | Minimum window hit rate in (0, 1]. |
| `--homozyg-snp` | 100 | Minimum markers in the complete run, at least two. |
| `--homozyg-kb` | 1000 | Minimum inclusive length in kb, rounded up to a whole base. |
| `--homozyg-density` | 50 | Maximum kb per marker, rounded down to whole bp per marker. |
| `--homozyg-gap` | 1000 | Two consecutive retained positions more than this many kb apart split the run. |
| `--homozyg-het` | unlimited | Maximum heterozygous calls in an entire run. At a positive cap, the next eligible heterozygote can start another run. Zero excludes heterozygotes. |

**Review PLINK edge cases.** The [minor allele filter](https://github.com/chrchang/plink-ng/blob/master/1.9/plink_filter.c#L3131-L3140) scales the cutoff by one minus 2⁻⁴⁴. At very small positive window thresholds, the integer hit requirement can round down to zero. If warned, review the threshold before using the output. A site without any called founders survives the MAF filter. The warning gives the number of such sites. Missing genotypes stay missing. The [PLINK 1.9 end loop](https://github.com/chrchang/plink-ng/blob/master/1.9/plink_homozyg.c#L2653-L2668) uses the remaining marker count as denominator after the last full window starts. When a chromosome has fewer than twice the window size minus one markers, this can lower the hit rate for some tail markers. A chromosome with no complete window contributes no runs.

The scan keeps one rolling window of packed genotypes and hit bits, sample counters and the current chromosome's marker metadata. It checks frequency before building windows. It splits a run at an ineligible marker, excessive gap or heterozygote cap and applies length, count and density criteria to the resulting whole run. The scan omits the optional PLINK extension, overlap pooling, legacy length mode and phenotype-specific summaries.

## Relating the scan to the papers

[P045, complete genomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/#Par41) specifies PLINK 1.9 without its ROH flags. Its [Extended Data Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/#Fig8) compares run count with total Mb per individual. Use NSEG and TOTAL_MB from `samples.tsv`. Applying the defaults is a comparison choice.

[P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/#p0110) reports a merged panel with 399,509 SNPs after filtering, MAF 0.05, hit rate 0.05, at most one heterozygote and five missing calls per window. Its description of 50 SNPs and 500 kb leaves the exact combination of window and segment settings uncertain. The following **sensitivity example** sets a 50-marker window, a 500 kb minimum length and a minimum of 51 retained markers. Repeat with `--homozyg-snp 50` and a new output directory. Neither setting guarantees a particular number of homozygous calls. Check HOM separately.

```sh
java -jar omicsmatic.jar plink-tools --task roh --bfile data/merged --out threshold51 \
  --maf 0.05 --homozyg-snp 51 --homozyg-kb 500 --homozyg-window-snp 50 \
  --homozyg-window-threshold 0.05 --homozyg-window-het 1 --homozyg-window-missing 5
```

## Independent comparison

Run [verify.py](plink-roh/verify.py) with Python 3.10 or later and a local PLINK 1.9 executable. Supply actual paths. No study genotypes are needed.

```sh
python plink-roh/verify.py --java /path/to/java --jar /path/to/omicsmatic.jar \
  --reference /path/to/plink --out comparison.json
```

The eleven synthetic cases compare PLINK's [.hom, .hom.indiv and .hom.summary reports](https://www.cog-genomics.org/plink/1.9/formats#hom) with all three Java tables. The verifier checks membership and endpoints, recalculates genotype counts and lengths, allows PLINK's display rounding, combines its case and control counts, and checks the undefined mean explicitly. In the synthetic sensitivity comparison, both programs found 23 segments at 50 markers and 10 at 51 markers on the same 360 retained sites. These counts apply only to the test panel.

For a larger check, run [panel.py](plink-roh/panel.py) with the same arguments and a new report file. Keep both scripts together. This synthetic panel has 399,509 markers across 22 autosomes and 96 people. It matches P180's reported marker count only. The Java scan runs with a 128 MiB heap limit. The verifier compares every segment boundary and marker count and checks each sample's number of runs and total length.
