# FitHiChIP coverage and bias

`fit-hichip coverage-bias` produces the per-bin raw coverage, peak indicator and bias used by FitHiChIP's coverage regression. In P013, supply the selected **1-kb raw Micro-C map** and the **MACS2 broad peaks** on the same mm9 genome. The paper calls loops at distances of 1 kb to 2 Mb. The coverage stage uses all cis contacts, including the diagonal, before that distance filter. Run `fit-hichip call-original` for the fitted interaction model and loop calls. [P013 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) · [FitHiChIP pipeline at the paper date](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/FitHiChIP_HiCPro.sh)

```sh
java -jar omicsmatic.jar fit-hichip coverage-bias \
  --map sample.mcool --resolution 1000 \
  --peaks OCT4.broadPeak --out new-coverage
```

The command selects `/resolutions/1000` in an MCOOL. Set `--resolution` to select another bin size. A plain Cooler defaults to its root group. Use `FILE::/group` for an explicit group. The native reader streams raw, fixed-bin contacts. It adopts chromosome lengths from the map unless you supply `--chrom-sizes`. In the upstream Cooler path, chromosome names beginning with a digit acquire the prefix `chr`. Names such as `X` keep their spelling. Use the resulting names in the peak and chromosome files.

For a tab-separated, joined pixel table, use `--interactions pixels.tsv[.gz] --chrom-sizes genome.sizes` in place of `--map`. Supply the joined raw contact table **before distance filtering**. Start with the header `chrom1 start1 end1 chrom2 start2 end2 count` or the original `chr1 s1 e1 chr2 s2 e2 cc`, using tabs between fields. Chromosome sizes have two tab-separated fields and no header. Contacts must have nonnegative integral counts and fixed genomic bins clipped at chromosome ends. BED or broadPeak inputs use their first three columns and may be gzip-compressed.

## Interpreting the tables

- `coverage.tsv` contains one row for each bin on a chromosome represented by a cis contact. Each contact contributes to both ends. A diagonal contact of count 5 contributes 10. Bins with zero coverage remain in the output. The original interval comparison removes one coordinate from each end of a coverage interval, so a one-base terminal bin receives zero.
- `IsPeak` uses the original R code's closed interval overlap for both bins and peaks. A peak starting or ending exactly at a shared bin edge can mark both bins. Multiple overlaps still produce a single indicator.
- `coverage-bias.tsv` adds `Bias`. FitHiChIP pools the included chromosomes, calculates mean positive coverage separately for peak and nonpeak bins, and divides each bin's coverage by the corresponding mean. Zero coverage has zero bias. A stratum without positive coverage also has zero bias. Genomic windows and chromosome slices change these denominators, even for central bins.

The run manifest records the raw-input checksums, bin counts, omitted chromosomes and both normalization means. The peak and coverage code is identical in tagged FitHiChIP 11.0 and the April 2024 revision. [Original coverage calculation](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/src/CoverageBin.r) · [Original bias calculation](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/src/BiasCalc.r)

**Warnings and recovery.** Check `WARNINGS.md` when chromosomes or peaks were omitted. If peak coordinates land outside every modeled bin, use the same coordinate origin for the peak file and contact map. For example, a locally indexed 8-Mb chr6 extract needs its mm9 offset subtracted from both peak endpoints. For a missing input or a genome with no matching cis records, `SKIP3` returns exit code 3. Restore the file or check the assembly, resolution and chromosome names. Invalid headers, negative counts, inconsistent sizes or malformed contact bins produce `FAIL2` and exit code 2. Correct the input and use a new output directory. Omit `--peaks` only when all bins should use the nonpeak denominator.

## Public-data comparison

The Java coverage and peak columns matched the original R output exactly for all 619,150 hg19 bins from 2,248,508 cis read pairs in the FitHiChIP example. The largest absolute difference in normalized bias was 4.55 × 10⁻¹³. On two 8-Mb mouse Micro-C extracts around Nanog, all 64,000 comparisons across four peak sets agreed, with a maximum absolute bias difference of 5.11 × 10⁻¹⁵. These window-specific estimates use contacts confined to the extract. [Numerical comparisons and source hashes](COVERAGE-COMPARISON.json) · [Mouse map and peak recovery](STUDY-REFERENCES.json)
