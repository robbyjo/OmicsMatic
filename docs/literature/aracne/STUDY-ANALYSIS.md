# CUMC epithelial network reconstruction

The original ARACNe-AP binary recovered 770 of 894 deposited CUMC-E regulatory edges represented in a separately defined panel (86.1%). Of its 2,930 inferred edges, 26.3% occur in the published regulon. The 2016 ARACNe-AP executable and the project’s original-tool adapter used the same 100 seeds. The source publication included more genes and regulators than this comparison. Unlisted pairs have unknown biological status. [Published CUMC-E network](https://doi.org/10.6084/m9.figshare.13160078.v2) · [Study attribution and source availability](PAPERS.md)

## Inputs and settings

All 242 epithelial profiles from GSE143584 were matched using their public GEO sample names. Counts were available for 31,228 uniquely named gene rows. A gene was retained if its estimated count reached 10 in at least 25% of the samples in any one of the three epithelial groups. This retained 16,218 genes. We rounded the estimated counts, estimated DESeq2 default ratio size factors and applied the blind negative-binomial variance-stabilizing transform (DESeq2 1.52.0, R 4.6.2). The cited paper does not fully specify its historical preprocessing. Our exact choices and their versions are recorded in the comparison. [Public study counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143584) · [Reference versions and checksums](STUDY-REFERENCES.json)

We required a minimum within-gene difference above 10⁻⁶ between adjacent sorted transformed values. This makes all 242 expression ranks unambiguous and leaves 6,414 eligible genes, including 613 of the 1,835 Supplementary Table 1 regulators. The panel used the first 64 eligible regulators in the published table order and the 2,048 additional genes with the largest median absolute deviations. The regulator list, expression panel and study-specific published edge subset were selected reproducibly, and published edges were only consulted after panel selection. The 2,112 genes provide 135,104 ordered non-self regulator–target pairs. Sixty of the 64 regulators appeared in the original distributed regulon.

## Original and native results

| Test | Original ARACNe-AP | Native Java |
| --- | ---: | ---: |
| One unresampled network with the study’s MI P=10⁻⁸ cutoff | 8 edges | 0 edges |
| Diagnostic one-network calculation at an absolute 0.04 nats, before DPI | 1,722 edges | 633 edges |
| Same diagnostic calculation, after DPI | 1,706 edges | 630 edges |
| DPI applied to the same 1,722 original candidates | 1,706 edges | Same 1,706 edges and identical directed MI |
| DPI applied to the same 8 original study-cutoff candidates | 8 edges | Same 8 edges and identical directed MI |

The original software calibrated P=10⁻⁸ to 0.11836691341803966 nats at 242 samples (seed 1). All eight edges from its single-network run occurred in the published regulon. Across the 135,104 pairs at the zero-cutoff diagnostic, original and native MI had Spearman correlation 0.909 and Pearson correlation 0.731. The median absolute difference was 2.84 × 10⁻¹⁶ nats, but the maximum was 0.126 nats. These differences affect thresholded edge membership. At the diagnostic 0.04-nat cutoff, 363 original pruned edges and 126 native pruned edges also occurred in the authors’ deposited panel. The native DPI check used the original candidate table unchanged, including four reciprocal pairs whose directed scores differed by up to 1.78 × 10⁻¹⁵ nats.

The 100-bootstrap reconstruction used original ARACNe-AP seeds 1–100, DPI, default Poisson consolidation at 0.05 and its multiplicity correction. The seed schedule is a reproducibility choice for this comparison. It is unknown which seeds P134 used. The eight single-network edges were also present in the 2,930-edge consensus. Randomly assigning targets within each regulator while preserving the number returned per regulator yielded 28.3 expected overlaps with the 894 published pairs. The central 95% of 9,999 randomizations covered 19–39 (seed 2714), compared with 770 observed. This null evaluates membership agreement under target exchangeability within regulators. The deposited file contains processed likelihood and mode of regulation, so there is no published raw MI value or bootstrap P value to compare for those edges. [Aggregate results, digests and comparisons](STUDY-COMPARISON.json)

**For paper-compatible inference, use a licensed ARACNe-AP runtime with `infer-original` or `network-original`.** The native `dpi` operation reproduced upstream pruning with the same real candidate tables. Native `infer` produced a different MI scale and different thresholded networks on these data. [Original runtime requirements](ORIGINAL.md)

## Reproducing the comparison

The following commands use fresh output directories, a user-supplied licensed 2016-04-01 ARACNe-AP JAR and its supported Java 8 runtime. Set `ARACNE_JAR`, `JAVA8`, `JAVA21` and `OMICS_JAR` to files on the analysis host. Python 3, R with data.table, readxl, jsonlite and DESeq2, and sha256sum are required. Restore each input with the generation-specific command in the references manifest into a directory named `sources`. The program stores intermediate expression matrices, network files and upstream logs in the named run directories. The retained output is the aggregate comparison.

```bash
study=tools/literature/aracne
Rscript --vanilla "$study/study_prepare.R" sources panel
python3 "$study/study_original.py" --panel panel --output original \
  --jar "$ARACNE_JAR" --java "$JAVA8" --jobs 4
python3 "$study/study_packaged.py" --panel panel --direct original --output packaged \
  --candidate "$OMICS_JAR" --jar "$ARACNE_JAR" --java8 "$JAVA8" --java "$JAVA21"
python3 "$study/study_sensitivity.py" --panel panel --output sensitivity \
  --candidate "$OMICS_JAR" --jar "$ARACNE_JAR" --java8 "$JAVA8" --java "$JAVA21"
Rscript --vanilla "$study/study_compare.R" panel original packaged sensitivity comparison.json
```
