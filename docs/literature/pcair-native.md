# Estimate ancestry PCs when participants are related

Use `genesis-tools pcair` to choose an unrelated group for genetic PCA and score the other participants on the same axes. The command runs locally in Java on an autosomal PLINK BED panel. No R installation, external KING program or network connection is required for the analysis.

**Choose the kinship input first.** A different panel, estimator or matrix order can change who defines the axes. For [P130](pcair-native/PAPERS.md), the authors ran KING before pruning and fitted PC-AiR after pruning. Use the original kinship input with the pruned BED files for that design. Computing KING again on the pruned panel changes the analysis.

## Try the included data

Build the CLI with `./gradlew executableJar` or `gradlew.bat executableJar`. From the project root, extract the synthetic data once and choose unused output directories. Python here only unpacks the ZIP.

```sh
python -m zipfile -e examples/genesis-tools/inputs.zip pcair-data
java -jar build/cli/omicsmatic-0.4.1.jar genesis-tools pcair --source king --bfile pcair-data/cohort --components 10 --maf 0.005 --missing-rate 0.01 --out pcair-computed --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar genesis-tools pcair --source matrix --bfile pcair-data/cohort --matrix-samples pcair-data/matrix-samples.tsv --kinship pcair-data/kinship.values.tsv --components 10 --maf 0.005 --missing-rate 0.01 --out pcair-supplied --no-config --no-log
```

Both examples select 36 of the 64 people to fit the axes, project 28 and retain 432 of 512 markers. The first eigenvalue is about 3.172891. On this fixture the two matrices agree. Do not assume this for other data.

## Prepare the panel and select one input

Use SNP-major BED, a six-field BIM with unique marker IDs, chromosomes 1–22 and two distinct alleles per row (neither `0` nor `.`), and a six-field FAM with unique family and individual ID pairs. Calls are BIM A1 counts of 0, 1 or 2, or missing. Preselect participants and variants, review strand and allele alignment across cohorts, remove unsuitable regions and perform the intended LD pruning before fitting. The command uses every supplied person and considers every supplied marker. It does not choose an ancestry group or apply a study-specific HWE filter.

| `--source` | Inputs and meaning |
| --- | --- |
| `king` | Compute SNPRelate-style KING-robust coefficients on this panel without family grouping. Full-panel QC removes monomorphic sites and sites above 1% missingness. The separate PCA filters below apply to the fitting set. |
| `matrix` | Supply `--matrix-samples` with a tab-separated `FID`, `IID` header and one row per FAM pair, in the original matrix order. Supply `--kinship` and optionally `--divergence` using the same roster. Each TSV has fields `row`, `column`, `value_hex`. Use one-based indices and finite hexadecimal doubles such as `0x1p-1` for 0.5. Include every cell exactly once, with the diagonal and both matching triangles. |
| `kin-file` | Supply `--kin-file FILE` with the original ten-column KING `.kin` report. Keep the columns FID, ID1, ID2, N_SNP, Z0, Phi, HetHet, IBS0, Kinship and Error, tab-separated. Each unordered pair must appear once, including zero estimates. Use a single common FID matching the FAM and globally unique IIDs. Literal `NA` and quoted IIDs are ambiguous here. |

The report reader uses the signed Kinship field, sets the diagonal to 0.5 and preserves the component and IID ordering used by `GENESIS::kingToMatrix` under C collation. A filtered report or a within-family file omitting between-family comparisons is insufficient. Supply a complete matrix in those cases. Never assume that a missing estimate is zero.

## Interpret and check the fit

Kinship determines relatedness. Without a separate divergence matrix the same values determine ancestry divergence. Default thresholds are `--kinship-threshold 0.02209708691207961` and `--divergence-threshold -0.02209708691207961`. Retain the matrix order for tie breaking. The software estimates allele frequencies and applies `--maf` (default 0) and `--missing-rate` (default 0.01) on the unrelated group alone, excluding monomorphic sites. These defaults are independent of preprocessing thresholds reported in a paper.

For each retained site with unrelated A1 frequency *p*, center the count at 2*p* and scale by the square root of 2*p*(1−*p*). A missing call contributes zero after centering. Let *Z* be this marker-by-person matrix, *U* its unrelated columns and *u* the unrelated count. Scale *U*ᵀ*U* to trace *u*−1 with factor *s*. For each unit eigenvector *v* and eigenvalue λ, a relative with column *z* receives *s z*ᵀ*U v* / λ. No per-person call-rate rescaling is applied.

Read `analysis-status.json` and **WARNINGS.md** before using any scores. Keep all output directories private.

- `scores.tsv` preserves FAM order and records the matrix row, subset, observed marker count, coverage and PCs. **Exclude NO_OBSERVATIONS from interpretation.** These rows have zero projections and carry no ancestry information. Review PARTIAL rows for missingness bias. An unrelated sample without any observed retained genotypes stops the fit.
- `variant-qc.tsv` reports the KING filtering decision or SUPPLIED, unrelated call counts, A1 frequencies, missing rates and the PCA decision in BIM order.
- `eigenvalues.tsv` reports the requested axes and their proportions of the full scaled trace. Signs can flip. Compare subspaces when eigenvalues are close.
- `kinship.tsv` contains the lower triangle including the diagonal, indexed by FAM row. It is an audit output. Matrix input requires the complete hexadecimal format above.
- `manifest.yaml` records input digests, settings, partition counts and the fit residual.

**If the command stops**, exit 3 (SKIP3) means a required file was unavailable. Restore the matching files and retry with a new directory. For exit 2 (FAIL2), check the diagnostic, IDs, complete matrices, panel and limits. No analytical tables are admitted on these failures. A fit with relatives needs at least two components because GENESIS 2.42.0 loses the score matrix dimensions for a single projected axis. Request fewer components than unrelated people and stay within the positive rank.

This dense implementation supports 2–1,000 people, 1–100,000 markers, at most 25 million calls and up to 100 axes. Heap checks apply. The `--maximum-products` limit (default one billion) applies separately to the KING marker-by-pair calculation, the retained marker count times the squared fitting count, and the retained marker count times the projected count times the number of axes. For larger studies use the original software with suitable resources. Splitting people into arbitrary batches would change the axes.

## Validation and limits

See [the seven study records](pcair-native/PAPERS.md) and [aggregate results](pcair-native/RESULTS.json). The controls check the exact, non-Bayesian [GENESIS PC-AiR](https://www.bioconductor.org/packages/release/bioc/manuals/GENESIS/man/GENESIS.pdf#page=41) and [SNPRelate](https://bioconductor.org/packages/SNPRelate/) path. The checks cover every sample role, matrix row, coefficient, selected marker, eigenvalue, variance proportion and coordinate. Only component signs may be aligned. An independent NumPy calculation unpacks BED and evaluates the projection formula for all people.

| Control | Fitted | Projected | Retained markers | PCs |
| --- | ---: | ---: | ---: | ---: |
| Synthetic, computed KING-robust or supplied matrix | 36 | 28 | 432 | 10 |
| Synthetic, single-FID report from KING 2.2.7 | 31 | 33 | 449 | 10 |
| Public chromosome 1 panel | 261 | 228 | 2,839 | 20 |

The [public benchmark](../../tools/literature/plink_genetic_pca/panel.py) uses donor labels from GEUVADIS to choose 344 people for marker selection at 80-kb spacing. PC-AiR then partitions all 489 people independently. Spacing alone does not establish linkage equilibrium. The maximum absolute score difference from R on this panel was below 2 × 10⁻¹³ after sign alignment. These roles are algorithmic selections on a small control panel. They do not establish pedigree relationships. Participant-level historical fits remain unverified.

### Repeat the comparison

The [verifier](../../tools/literature/pcair_native/verify.py) and [R control](../../tools/literature/pcair_native/reference.R) use Python 3.11 with NumPy 1.26.4 and a private R 4.6.1 library containing GENESIS 2.42.0, SNPRelate 1.46.0, gdsfmt 1.48.2, RhpcBLASctl and their dependencies. Place `1000G.EUR.QC.1.{bed,bim,fam}` from the [CELLECT manifest](cellect/ORIGINAL-REFERENCES.json) and `expression.gz` from the [GEUVADIS manifest](allelicseries/ADAPTER-REFERENCES.json) in one input folder. The verifier checks all four hashes. Use a new private working directory for `--out`. Replace the paths below with local paths.

```sh
python tools/literature/pcair_native/verify.py --jar build/cli/omicsmatic-0.4.1.jar --rscript Rscript --library R-library --inputs references --out validation-private --king private/king.exe
```

The optional `--king` comparison requires a permitted Windows KING 2.2.7 executable matching the recorded hash. Omitting it skips that one check and prints SKIP3. The reference script uses FAM order for the supplied example matrix. The native reader also accepts a permuted roster. The checks exercise different thresholds, disconnected kinship blocks, all-unrelated fitting, an unobserved relative, a missing report, an incomplete report and the single-axis failure. Only aggregate comparisons are published.
