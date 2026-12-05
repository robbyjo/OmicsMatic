# eCAVIAR colocalization

`ecaviar` runs the original two-trait eCAVIAR 2.2 program for one locus. It uses each trait's signed Z scores and signed LD correlation matrix to estimate marginal causal probabilities under a multicausal model. The original program multiplies the two marginal causal probabilities for each variant to obtain CLPP. [Pinned source](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc) · [eCAVIAR paper](https://doi.org/10.1016/j.ajhg.2016.10.003)

```sh
java -jar omicsmatic.jar ecaviar --no-config \
  --gwas-z gwas.tsv --gwas-ld gwas.ld --gwas-ld-variants gwas-axis.tsv \
  --qtl-z qtl.tsv --qtl-ld qtl.ld --qtl-ld-variants qtl-axis.tsv \
  --max-causal 2 --rho 0.95 --executable /path/to/bin/eCAVIAR --out new-locus
```

## Inputs and harmonization

Each Z table has the header `rsid chromosome position allele1 allele2 z`. Each LD axis file has `rsid chromosome position allele1 allele2`. Supply the same coordinate build and chromosome naming convention for both traits. `allele1` is the effect allele for Z and the counted allele for LD. Each LD file is a headerless square whitespace-delimited matrix in the order of its corresponding axis. All four axes must agree row for row. The adapter checks variant uniqueness, coordinates, allele order, finite statistics, matrix dimensions, unit diagonal, symmetry and correlation bounds. It accepts gzip inputs ending in `.gz`. Resolve allele swaps, strand differences and ordering before running. For a change of coded allele, both the corresponding Z sign and the matching LD row and column signs must reflect that change.

**Original files without allele metadata.** Add `--alignment ids` only when this limitation applies. Supply two original-format headerless ID/Z files and a separate ordered ID list for each LD matrix. The optional headers are `rsid z` and `rsid`. Create ID lists from documented LD axis order. The program warns that identifiers alone cannot verify allele orientation.

The maximum number of causal variants defaults to two and reduces to one for a single-variant input. Original `rho` defaults to zero, which selects at least the top-ranked variant in each trait. Choose an explicit probability such as 0.95 when the application calls for it. Its allowed range is zero inclusive to one exclusive. Model enumeration grows with locus size and the causal cap. An optional `--timeout-seconds` bounds a run.

## Outputs

The new output directory contains a manifest, scientific results and any warnings. Within `results/` the names beginning with `ecaviar_` reproduce the original output files.

| Files | Meaning |
| --- | --- |
| `ecaviar_1_post`, `ecaviar_2_post` | Per-variant posterior tables for GWAS and QTL respectively. Column 3 is the marginal causal probability. Column 2 divides each variant's weight by the sum across variants. |
| `ecaviar_1_set`, `ecaviar_2_set` | Original per-trait selected variant sets under the supplied rho. |
| `ecaviar_1_hist`, `ecaviar_2_hist` | Probabilities for zero through the requested maximum number of causal variants. |
| `ecaviar_col` | All variant-level sharing results. Column 3 contains CLPP. Column 2 contains the normalized share across variants at this locus. |
| `ecaviar_1.log`, `ecaviar_2.log`, `external.log` | Original per-trait likelihood outputs and program console log. |
| `locus-variants.tsv` | Each variant's original printed CLPP, per-trait set membership, intersection membership and maximum-CLPP flag. |
| `locus-summary.tsv` | Variant and set counts, number present in both sets, maximum printed CLPP and count tied for that maximum. |

**LD and histogram warnings.** The adapter reports negative eigenvalues below −1e−7 and the minimum eigenvalue for each LD matrix when Java diagnostic memory permits. The original matrices are passed to eCAVIAR unchanged. The authors’ GWAS matrix has eight eigenvalues below −1e−7 and a minimum near −0.0169. On the upstream 75-variant IGAP/CARDIOGENICS control, the original GWAS causal-count histogram sums to approximately 0.752 with a two-causal cap. The adapter preserves those values and reports a warning for nonunit histogram mass.

The program verifies the complete output axes, finite probabilities, all marginal products and the normalized CLPP column. Ties refer to the precision in the original output. The input names follow the original GWAS and QTL slot labels. Both slots can hold molecular QTLs. P183 compared pairs of expression or splicing traits in human brain. Its application specified up to two causal variants and at least ten variants per tested locus, with effect-aligned hg19 summary statistics and LD from 10,000 European-ancestry UK Biobank participants. The ten-variant minimum belongs to that study. [P183 source and figure counts](literature/ecaviar/P183.md) Applying its interpretation to another locus requires matching the study selection rules and LD panel.

**If the runtime is unavailable**, the command exits 3 and writes the installation action to `WARNINGS.md`. Use the source-pinned installer and select the built binary with `--executable` or `ECAVIAR_EXECUTABLE`. The default private installation is `~/.local/opt/omicsmatic/ecaviar/135b58b/bin/eCAVIAR`. On Linux, provide GNU Make, a C++ compiler, BLAS/LAPACK and the installed GSL include and library directories. Use a fresh work directory and an unused installation prefix. Substitute the two GSL paths for your installation.

```sh
python3 tools/literature/ecaviar/install.py \
  --work /path/to/new-build --prefix ~/.local/opt/omicsmatic/ecaviar/135b58b \
  --gsl-include /path/to/gsl/include --gsl-lib /path/to/gsl/lib
```

The qualified Linux executable is identified by SHA-256. Alternative builds produced by the pinned installer are checked against their adjacent runtime manifest. An input, execution or numerical failure exits 2. Inspect `WARNINGS.md` and any original files in `diagnostics/` before rerunning into a fresh directory. [Pinned installer](../tools/literature/ecaviar/install.py)
