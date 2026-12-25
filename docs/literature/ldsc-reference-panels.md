# From LD scores to partitioned heritability

The [LDSC annotation builder](ldsc-make-annot.md) writes rows for the input BIM. LD scoring can then discard markers after sample selection. Using the earlier annotations with the later scores can change the population behind the enrichment calculation.

Set `"export_panel": true` in the [scoring request](../../examples/ldsc-reference/binary-annotations/request.json) to export the retained rows alongside the scores. Omitting this optional JSON boolean, or setting it to false, preserves score-only output. This workflow needs Java 17+ and the complete OmicsMatic JAR. It requires no Python installation for analysis.

## Run one chromosome

Use one autosome with positive, nondecreasing integer BP. Check the assembly, map, sample selection, ancestry, marker identities, allele coding and declared annotation order. For a new panel use the [BED or gene window workflow](ldsc-make-annot.md) to generate `reference.tsv`, or provide a matching table yourself. Use explicit coordinates, chunk size, window and MAF threshold appropriate to the reference. The small example's settings are for testing.

1. Prepare a new request alongside the data. Set `out` to `panel` and enable `export_panel`. Paths in the request resolve from its directory.
2. Score and check the completion marker, admission, warnings, filter audit and count tables. Verify the map in `variant-map.tsv`. The common and full counts refer to different marker populations.
3. Prepare the [trait manifest, summary statistics and a separate weight prefix](ldsc-stratified-panels.md). For this example, run from the directory containing the request. A partitioned fit needs at least two varying LD scores and a full-rank design across deletion blocks. Single-column scores can supply one prefix in a multi-prefix model.

```sh
java -cp omicsmatic.jar org.jlinalg.cli.LdscReferenceCli --request request.json
java -jar omicsmatic.jar ldsc-tools partitioned --ref-ld panel/reference --frqfile panel/reference --overlap-annot true --w-ld weights --traits traits.tsv --out fit
```

For the full retained population replace `--frqfile panel/reference` with `--not-m-5-50 true`. For a genome-wide fit score the autosomes separately and use the chromosome prefixes documented in the regression guide. Never pool files with different sample rosters or incompatible marker order.

| Output | Population and purpose |
| --- | --- |
| `panel/reference.annot.gz` | Every retained SNP, in selected BIM order. CHR, BP, SNP, CM and ordered annotation values. CM preserves the BIM value even under BP or retained-index scoring. |
| `panel/reference.frq` | The same SNPs and order, with CHR, SNP, BP and selected-sample MAF. Missing calls do not enter the allele frequency. |
| `panel/reference.l2.M` and `.M_5_50` | Per-column sums for all retained and strictly common markers respectively. |
| `panel/reference.l2.ldscore.gz` | The printed subset. The trait and weight intersections may narrow it further. |

Binary and continuous annotations retain their values. Unpartitioned jobs emit a constant base column. Printed SNP selection never limits the annotation or frequency files. The export standardizes a leading `chr` on chromosomes 1–22 across all three files. Use single-token SNP IDs and annotation names without double quotes, missing markers (`.` or `NA`) or reserved annotation names (`CHR BP SNP CM`). No ID repair, sorting, liftover or inferred map is provided.

**Do not round frequencies.** A2 frequencies 1/20 and 19/20 give slightly different double-precision MAFs after complementation. Java retains the original scoring decision. For the latter case the exporter writes scientific notation to preserve the strict filter in the [CBIIT reader](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/parse.py). In the test environment pandas 2.3.3 rounds the plain decimal down to 0.05. Scientific notation recovers the correct mask, with a one-unit difference in the last binary place of the parsed number. Check M and the actual selected markers again when using a different reader.

**On exit 3** restore the missing input, permissions or complete runtime, or skip the dependent analysis if installation is unavailable. **On exit 2** inspect the failed stage and correct the marker order, counts, sample design, numeric or storage limits. Retry in a fresh directory. Use scores only with exit 0, `COMPLETED.json` and `analysis.json` showing `result_admitted=true`. For regression check `analysis-status.json`, `traits.tsv` and `WARNINGS.md`. Interpret only OK traits.

## What was checked

The [nine article examples](ldsc-make-annot.md) include [sQTL gene windows](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/), [osteoarthritis modules](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/) and [cell-type accessible regions](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/). They illustrate the use of annotation-dependent heritability models. The comparison here uses synthetic data. Reproducing a paper requires its actual reference population, baseline, trait statistics, QC, weights and software edition.

The [end-to-end checker](../../tools/literature/ldsc_stratified/bridge.py) modifies a copy of the [synthetic MAGMA fixture](../../src/test/resources/magma/fixture-provenance.json) to include rare, monomorphic and exclusively heterozygous markers. It independently decodes genotypes, checks gene membership against the fixture's recorded gene assignments, and recomputes the score matrix using NumPy. It passes the Java files directly to the original CBIIT 3.0.2 reader and [Hsq estimator](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/regressions.py). For this control, the base score supplies the weight column. Z magnitudes come from two-sided P values and only enter the model squared.

Of 995 markers, 993 contributed to scores, 968 were common, 850 were printed and 784 entered each regression. The checks cover 3,400 scores, 488 numeric fit comparisons including 80 block deletions, four undefined values, two overlap matrices and the complementary-frequency example. Missing and reordered frequency controls verify exit codes 3 and 2. See the [package checks and numerical differences](ldsc-reference-panels/RESULTS.json). The older reference workflow's source hashes identify its historical snapshot.

To rerun, use a checkout of [CBIIT LDSC at the tested commit](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0) with original LF bytes. The checker verifies the source files against [pinned hashes](../../tools/literature/ldsc_stratified/panels.py). The comparison used Python 3.13.13 with NumPy 2.4.4, SciPy 1.17.1, pandas 2.3.3 and bitarray 3.8.0. Use a fresh output path.

```sh
python -B tools/literature/ldsc_stratified/bridge.py --java /path/to/java --jar /path/to/omicsmatic.jar --ldsc /path/to/ldsc --out checks
```
