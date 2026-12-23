# Fit genetic principal components and project additional samples

Use `plink-tools --task pca --engine native` for exact PCA of a human autosomal PLINK BED fileset. It fits the existing [Java genetic PCA model](../../src/main/java/org/jlinalg/genetics/GeneticPrincipalComponents.java) on a declared set of hard calls, then writes PLINK-format weights and an optional projection for other people in the fileset. No PLINK installation is needed for this command.

**Before fitting**, select samples and perform appropriate genotype QC, relatedness review and LD pruning. The command uses the panel supplied. It cannot establish ancestry or independence of samples. The [paper-by-paper notes](plink-genetic-pca/PAPERS.md) explain which steps and assumptions apply. For P191 see [seeded approximate PCA in Java](plink-approx-pca.md) or the [original PLINK 2 approximate workflow](../../examples/plink-tools/PCA.md).

## Try a small example

Run from the repository root with a new output directory and your JAR path.

```sh
java -jar omicsmatic.jar plink-tools --task pca --engine native --pca-weights plink2 \
  --bfile examples/plink-tools/pca/known --samples examples/plink-tools/pca/samples-all.tsv \
  --variants examples/plink-tools/pca/panel.txt --genome-build unspecified \
  --chromosome-scope autosomes --unresolved-alleles error --algorithm exact \
  --components 5 --pca-missing mean --missing-genotypes allow --minimum-reference-calls 2 \
  --project-samples examples/plink-tools/pca/targets.tsv --out pca-results
```

The [example files](../../examples/plink-tools/pca/) include 128 synthetic people. The command fits five components on 125 people using 87 markers. It projects three additional samples in the requested order. One has all 87 calls and the other two have 49 each. The expected warning asks you to inspect missing calls. For the founder-frequency example, replace `samples-all.tsv` with `samples-founders.tsv` and use a new output path. The 125 fitted people remain the same, and only 123 contribute to allele frequencies.

## Prepare the inputs

| Input | Required contents |
| --- | --- |
| `--bfile` | Common prefix for SNP-major .bed, .bim and .fam files. Provide diploid biallelic autosomal hard calls. |
| `--samples` | Tab-separated header `fid iid fit frequency_reference`. Each original FAM pair exactly once. Use yes or no for each role. |
| `--variants` | One unique original BIM ID per line without a header. The fit uses BIM order. Include only resolved autosomal markers. |
| `--project-samples` | Optional TSV with columns `fid iid`, listing distinct non-fitted FAM pairs in the desired output order. |

Declare the build explicitly. The command does no liftover. The first BIM allele (A1) is counted even when it is the more frequent allele. Frequencies are based only on nonmissing calls from the declared reference. A target included in that reference changes the estimated frequencies. Exclude it from both masks for an independent projection.

Choose `--missing-genotypes error` to reject missing calls or `allow` to apply the declared policy. A legacy `upstream` setting in a recipe is interpreted as allow with a warning. A marker with zero reference variance, too few reference calls, no observed fitted calls or an unknown ID fails the run. A fitted person with no observed panel calls also fails. No automatic marker removal or allele flip occurs.

## Interpret the results

Read `sample-reference.tsv` and `variant-reference.tsv` first. They connect original IDs to temporary ones, list membership, and record allele frequencies and call counts. Keep the individual-level outputs private.

* For marker j with reference frequency p, the standardized A1 dosage is `Z = (dosage − 2p) / sqrt(2p(1−p))`. With `--pca-missing mean`, missing entries contribute zero and the relationship matrix divides each cross-product by the full marker count M. With `pairwise`, it divides by the count observed in both samples. Pairwise denominators can yield negative eigenvalues. Review the complete descending `spectrum.tsv`.
* `eigenvalues.tsv` contains the retained positive eigenvalues. `eigenvectors.tsv` holds unit-length fitted components in FAM order. The entry with greatest magnitude is oriented positive. Column signs can differ from PLINK. Align each column and its corresponding weights together. Rotations within tied eigenspaces make individual axes nonunique.
* `variant-weights.tsv` follows the chosen convention. For eigenvector v and eigenvalue λ, let w be the marker’s standardized row dotted with v and divided by √λ. Missing standardized values contribute zero. The plink1 convention emits w for A1 and requires pairwise fitting. The plink2 convention emits w/2 for REF (BIM A2) and −w/2 for ALT (BIM A1) with either missingness policy. These labels follow the BED import convention. Verify reference alleles against the assembly before downstream use.
* `projection-weights.tsv` contains the A1 frequencies and fixed coefficients `Z v / (M λ)`. A target’s standardized dosages multiply these coefficients to give `projected.tsv`. Missing centered dosages contribute zero. Fully unobserved targets have NA scores. The transform is linear even after a pairwise fit, so projecting training data need not recover the pairwise coordinates. Using PLINK allele weights directly here would produce a different scale.
* `eigen-quality.tsv` checks each retained eigenpair against the actual relationship matrix. The default relative residual limit is 10⁻⁷. A component boundary splitting a numerical tie or a request above positive rank fails. Review the marker panel, data quality and requested dimension.

**Resource limits.** The native solver supports at most 1,000 fitted people, 100,000 selected markers, 25 million input cells per matrix and 500 million pair products. A fit costs M times the square of the number of fitted samples. A projection costs M times target count times retained components. The core solver has a 256 MiB estimated storage limit. The retained-memory setting also covers caller-owned dosages. The estimates exclude JVM and backend overhead. Smaller declared bounds apply. For a larger analysis consider the original PLINK commands and review their memory and approximation policies.

**If the analysis stops**, read the terminal, `analysis-status.json` and any `WARNINGS.md`. **SKIP3** indicates a missing prerequisite. Restore the named input or authorized runtime and retry in a new directory. **FAIL2** indicates invalid options, rejected inputs, resource limits or a failed numerical check. Correct the reported problem before rerunning. Failed native analyses publish no score tables.

## Verification

[Results and input hashes](plink-genetic-pca/RESULTS.json) cover six synthetic profiles and three chromosome 1 comparisons. Each uses the [original pinned PLINK programs](../../examples/plink-tools/PCA.md) and a separate NumPy calculation. An independent BED decoder reconstructs the entire relationship spectrum, fitted vectors, linear coefficients and projected scores. We compare signs by component, preserve row order and allow the original program’s printed rounding precision. The synthetic reports are checked against the archived outputs after mapping temporary marker IDs back to original IDs and normalizing line endings.

The public control matches 344 of 462 GEUVADIS expression labels to a 489-person European 1000 Genomes Phase 3 panel and projects the remaining 145 reference samples. Only the fitted group determines the benchmark marker set and frequencies. From 779,354 chromosome 1 records, the [selection script](../../tools/literature/plink_genetic_pca/panel.py) selects 2,839 nonpalindromic SNPs with rs IDs, call rate ≥99% and MAF ≥5%, nearest each populated 80 kb bin center. This deterministic spacing does not establish LD independence. The selected fitted genotypes are complete. Synthetic tests exercise missing calls. P249 used a different release. This comparison does not reproduce the paper’s expression corrections or cohort results.

To repeat the comparison, supply a verified PLINK runtime, Python 3.11 with NumPy, and the three chromosome 1 files named `1000G.EUR.QC.1.{bed,bim,fam}` from the [CELLECT manifest](cellect/ORIGINAL-REFERENCES.json) plus `expression.gz` from the [GEUVADIS manifest](allelicseries/ADAPTER-REFERENCES.json). Use a private new directory for the generated validation results.

```sh
python -B tools/literature/plink_genetic_pca/verify.py --inputs INPUT_DIR --jar omicsmatic.jar \
  --home SEALED_PLINK_HOME --out NEW_VALIDATION_DIR
```

See the original [PLINK 1.9 PCA](https://www.cog-genomics.org/plink/1.9/strat#pca) and [PLINK 2 PCA](https://www.cog-genomics.org/plink/2.0/strat#pca) documentation.
