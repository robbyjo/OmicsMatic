# Association and population genetics workflows

Use the [paper catalog](literature/catalog-20261215/README.md) to find the original study, operation, version and source. Each command covers a defined analysis. The comparisons below test software behavior. The original participant-level studies have not been repeated.

| Study | What to run | What to verify |
| --- | --- | --- |
| [R042](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) | [gpu-coloc](gpu-coloc.md) compares log Bayes factors and marginal associations on CPU | On the public example, 9 of 26 pairs passed both coverage checks. Both implementations retained the same two pairs at PP.H4 > 0.9. |
| R042 | [MRLocus](mrlocus.md) estimates the slope and dispersion from selected effects | Follow the released slope workflow, check alignment, inspect chain diagnostics and distinguish instrument selection from colocalization. |
| R042 | [MR-link-2](mr-link-2.md) models regional LD | Check the reference panel, frequency filters, window and excluded alleles. The separate MR-PCA command addresses a different estimator. |
| [R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) | [MegaPRS](megaprs.md) fits single-trait model grids | Tune using independent data. The downstream multitrait model and h2gene remain separate. |
| [R039](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) | `gcta-tools --request REQUEST.json` runs the [GCTA workflow](../src/main/java/org/jlinalg/cli/GctaWorkflowCli.java) | Select FASTGWA_BINARY for the related-sample binary model. Supply the original GCTA runtime and matching sparse relationship matrix. |

The R039 SPARK analyses use separate case definitions for diagnosis before 6, before 11 and after 10 years. The first two groups overlap. Preserve controls and adjust for recruitment age, sex and ten genetic principal components, with the study's variant frequency filter. The existing GCTA 1.94.1 checks compare direct and loaded models in a generated 512-person, 4,096-variant dataset on Windows and Linux. The catalog treats fastGWA-GLMM as another name for this tested family operation. No SPARK genotypes were used.

## Additional commands available from source

Run `java -jar omicsmatic-0.4.1.jar COMMAND --help` with a JAR built from this source and replace COMMAND with a name below. Confirm options and upstream versions before comparing studies.

| Command | Paper | Scope |
| --- | --- | --- |
| hornet-remap | P007, R002 | Prepare allele-swapped reads and check remapping positions. Match the external aligner and pairing settings. |
| bedops | P013 | Convert WIG signal and map intervals. Preserve the study's normalization. |
| psmc | P025 | Work from prepared diploid observations. Check interval definitions and scaling assumptions. |
| ape | P054 | Analyze dissimilarity by principal coordinates. Report corrections for negative eigenvalues. |
| treemix | P071 | Compare population trees and residuals. Retain population order, root and migration settings. |
| phylip | P071 | Summarize bootstrap support with native consensus or original consense 3.697. |
| selscan | P109 | Compare XP-EHH across aligned populations, with population order and scaling recorded. |
| tassel | P171 | Work from multiple alignment format blocks and matching reference coordinates. |
| xpclr | P171, P248 | Scan ordered populations with explicit map units and window limits. |
| tskibd | P209 | Extract shared ancestry segments with a defined map, sampling interval and length threshold. |

## If an analysis cannot run

**SKIP3** indicates an unavailable prerequisite. Restore the named input or install the documented dependency where permitted. If installation or licensing is unavailable, leave that analysis skipped. **FAIL2** indicates invalid settings, inputs or execution. Read the diagnostic and any `WARNINGS.md`, correct the cause and retry in a new directory. Do not use incomplete outputs as estimates.
