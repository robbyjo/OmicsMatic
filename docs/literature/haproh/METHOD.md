# Interval calls, ROH length classes and population size

hapROH 0.70 and OmicsMatic produced the same interval endpoints on four measured chromosome inputs from the Chalcolithic southern Levant. On the authors’ published nine-person cohort, Java recovered all 38 deposited ROH using the source wrapper’s threshold of more than 50 SNPs/cM. The 38 segments totaled 748.01 cM. Five people had zero calls. [Chromosome and cohort comparisons](METHOD-COMPARISON.json) · [Authors’ data and notebook](https://github.com/hringbauer/hapROH/tree/0ceb29c021b942df0ea5f1d23b61e465953760b0/Notebooks/Vignettes)

## Chromosome intervals

```sh
java -jar omicsmatic-0.4.1.jar haproh segments \
  --posterior posterior0.csv --map map.csv --positions pos.csv \
  --iid sample --chrom 20 --out chromosome-20
```

Each file has one value per marker. The posterior is the probability of the non-ROH state, the map is in Morgans and the physical positions are GRCh37 base pairs. The upstream caller reads posteriors printed to six decimals and genetic map positions to eight. With default settings, a candidate run requires `1 − posterior0 > 0.999` and a genetic span strictly greater than 2 cM. Runs on the same chromosome merge sequentially when the gap is below 0.5 cM, both spans are at least 2 cM and one spans at least 4 cM. The final span must exceed 4 cM. These are the multi-chromosome caller’s settings. To reproduce the standalone Python `PostProcessing` class’s 5 cM final filter, pass `--min-final-cm 5`. [Upstream postprocessor](https://github.com/hringbauer/hapROH/blob/v0.70/package/hapsburg/postprocessing.py)

The CSV contains zero-based marker indices with exclusive `End`, and genetic and physical coordinates at the first and last included markers. `--extend-snps` changes marker and genetic boundaries before merging. hapROH preserves physical endpoints from the unextended run during this step. Marker indices and map values must be interpreted accordingly.

| Measured input | Markers | Default calls | Permissive calls | SNP-extended calls |
| --- | ---: | ---: | ---: | ---: |
| Chr 20, standard | 19,815 | 1 | 8 | 5 |
| Chr 20, low-memory | 19,815 | 1 | 8 | 5 |
| Chr 20, full reference | 19,815 | 1 | 15 | 8 |
| Chr 22, default zero-call sample | 9,859 | 0 | 9 | 4 |

Each of the 12 profiles matched every numeric field and chromosome/sample identity. Default chr 20 tract lengths were 23.49 cM for the reduced reference and 26.10 cM for the full reference. The sensitivity settings and exact input hashes are available for replay. [Verifier](../../../tools/literature/haproh/segments_compare.py) · [Comparison](METHOD-COMPARISON.json)

## Summarize individuals and populations

```sh
java -jar omicsmatic-0.4.1.jar haproh summarize \
  --manifest cohort.tsv --min-snps-per-cm 50 --plot true --out cohort-results
```

The tab-separated manifest has `iid`, `pop` and `path` columns. Each path is relative to the manifest or absolute. Provide a chromosome `roh.csv` or an individual `roh_full.csv`. A sample may have several nonoverlapping chromosome files in source order. Represent an analyzed person with zero calls by an actual header-only file. An absent file yields **SKIP3** with instructions in `WARNINGS.md`. An invalid or repeated segment file or conflicting metadata yields **FAIL2**. Restore the missing input or correct the manifest, then use a fresh output directory.

- `roh_full.csv` concatenates input calls. `summary.csv` gives individual maxima, cumulative lengths in cM and counts strictly above each cutoff after the cohort merge and density filter. `--cutoffs-cm` accepts increasing thresholds. The default lower cutoffs are 4, 8, 12 and 20 cM. The default density is greater than 100 SNPs/cM from `combine_ROH_df`. Pass 50 to reproduce `pp_individual_roh`. Both length and density filters are strict.
- `length-bins.tsv` gives the disjoint classes (4,8], (8,12], (12,20] and >20 cM. `population-summary.tsv` averages individual cumulative lengths within each named group, including zero-call people.
- An optional integer `covered_snps` column produces `p071-coverage.tsv`. P071 included samples at 29,000 or more covered SNPs and used a high-confidence label strictly above 400,000. Lower coverage samples in the manifest remain available for separate analyses. These labels are the study’s inclusion and reporting conventions. [Shimao Methods](https://doi.org/10.1038/s41586-025-09799-x)
- With `--plot true`, `expected-length-bins.tsv` and the `roh-classes-*.pdf` figures compare observed lengths with three cousin degrees and five finite-population scenarios. The default source formulas use 22 chromosome spans, 10,000 integration points per class and a 300 cM upper bound on the final expected class. All eight reference bars repeat alongside up to 24 observed people per page on a common vertical scale. The released plot showed all 17 labels in the nine-person comparison. The same plotting class showed all 32 labels on a full page and all 11 on its three-person continuation page. Against the authors’ Python curves, the maximum discrepancy among the 32 expected values was below 4.6 × 10⁻¹³ cM. [Original expectation functions](https://github.com/hringbauer/hapROH/blob/v0.70/package/hapsburg/PackagesSupport/roh_expectations.py)

## Fit recent diploid effective population size

```sh
java -jar omicsmatic-0.4.1.jar haproh population-size \
  --manifest selected-cohort.tsv --min-cm 4 --max-cm 20 --out fit
```

This command profiles the error-free autosomal 1240K ROH model over 1,000 log-spaced haploid sizes (2Ne) from 100 to 100,000. It uses every person in the supplied roster, including those with no segments in the selected range. Individual ROH lengths are loaded directly from each supplied interval table. Apply cohort selection first. The output gives both 2Ne and diploid Ne and the full likelihood curve. The support interval includes grid points within 1.92 log-likelihood units of the maximum. A warning identifies a search-boundary hit, with instructions for widening the grid. The limits follow the source’s independent-block model. [Source likelihood](https://github.com/hringbauer/hapROH/blob/v0.70/package/hapsburg/PackagesSupport/fit_ne.py)

| ROH range | Southern Levant diploid Ne (95% interval) | Ranis published diploid Ne (95% interval) |
| --- | ---: | ---: |
| 4–8 cM | 5,508 (2,721–13,817) | 319.0 (250.4–417.7) |
| 4–12 cM | 4,897 (2,628–10,698) | 319.0 (253.9–406.3) |
| 4–16 cM | 5,176 (2,778–11,306) | 310.3 (250.4–393.0) |
| 4–20 cM | 5,284 (2,856–11,543) | 299.7 (241.9–374.0) |

The authors’ vignette retained eight of nine people with cumulative ROH above 20 cM totaling less than 50 cM. Its saved 4–20 cM estimate and confidence limits matched the original 0.70 runtime. The Java implementation matched the original optimum and both profile limits for all four length ranges. Across 4,000 log-likelihoods, maximum absolute error was below 6.9 × 10⁻¹³. The notebook displays the source dataframe divided by two, which also halves the displayed sample count. The eight-person roster was verified directly.

The Ranis values come from Supplementary Table 8.2. The supplement specifies at least 300,000 covered 1240K SNPs and cites the Fernandes et al. ROH likelihood method. The adjacent Table 8.1 describes pairwise IBD. The two cohorts and their selection criteria differ. [Ranis publication](https://doi.org/10.1038/s41586-024-08420-x) · [Fernandes method, supplementary p. 73](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2020_FernandesSirak_Nature_Caribbean_Supplement.pdf#page=73) · [Paper-specific checks](PAPERS.md)

The public vignette files are recoverable by exact GCS generation and SHA-256. The archive preserves the byte-identical upstream interval CSVs, cohort table and notebook. The private scientific archive holds the original and native measured outputs, with full member readback. [Reusable reference](METHOD-REFERENCES.json) · [Measured output retention](METHOD-RETENTION.json)
