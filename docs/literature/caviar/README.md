# CAVIAR single-trait fine-mapping

Use `omicsmatic caviar finemap` to estimate which variants in one locus could explain a trait association. Supply signed Z scores and matching signed LD. The output includes each variant's posterior probability, the credible set, the posterior distribution of causal-variant counts and the probability that the chosen set contains every causal variant. [Native inputs and interpretation](NATIVE.md)

| Command | Use |
| --- | --- |
| `caviar prepare-ld` | Convert a PLINK `--r` pair table and gene-specific Z scores into a position-ordered numeric matrix and matching Z file. The command also exports the labelled matrix used by the P104 Perl script. |
| `caviar finemap` | Fit the 2.0 or 2.2 model in Java. Use `--profile p104` for the study's one-causal model and locus thresholds. |
| `caviar original` | Run a locally installed original 2.0 or 2.2 executable and validate the numeric output before reporting a fit. |

**For P104, verify the matrix format and version.** The authors' deposited Perl script outputs row and column labels. Passing that file directly to their cited executable fails. Pass the prepared numeric `locus.ld` together with its matched axis and Z scores. The paper reports version 2.0.0, while a date in the analysis script predates the upstream 2.0 release. P104's cohort-matched LD, Z scores and per-gene sets are still needed to reproduce the exact study fits. [Preparation and original command](ADAPTER.md) · [P104 study evidence](PAPERS.md)

Seventeen local tests passed. An independent enumeration checked 32,738 configuration probabilities in 24 fits from four human loci, including transformed controls. All 22 fits with reportable original results matched the original set membership and printed probabilities. For the IGAP two-causal fit, 2.0 stopped on a singular inverse and 2.2 returned a count histogram whose probabilities summed to about 0.752. The independent calculation supports the finite native results in those two cases. An external NIH example also has a different absolute likelihood despite matching both selected variants. [Native comparisons](NATIVE-COMPARISON.json) · [Original software comparisons](ORIGINAL.md) · [Package and test record](BUILD.json)

Using independent GTEx frontal-cortex data, the 2.0 native and original commands selected the same sets for EGFR (2 of 15 variants), NGEF (21 of 24) and RERE (3 of 5). Both excluded SUPT3H because its strongest absolute Z was 0.931. At a separate measured LDLR locus from 445 GEUVADIS participants, all four original-adapter fits matched direct execution. The Java LD preparation matched the original Perl output on 2,415 signed PLINK correlations. [Brain comparison](STUDY-NATIVE.json) · [LDLR comparisons](ADAPTER-HUMAN.json) · [PLINK preparation](ADAPTER-PREPARE-LD.json)

**A skip or failure requires attention.** Exit code **3** means a required runtime or input is unavailable, a runtime version is unsupported, or the study profile excluded the locus. Exit code **2** means a submitted input or fit failed validation. Open `WARNINGS.md` in the output directory for the reason and corrective action. If LD and Z use different alleles, correct their orientation before interpreting the posterior. [Diagnostic checks](ADAPTER-DIAGNOSTICS.json)
