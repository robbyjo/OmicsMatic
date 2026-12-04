# SIFT and PolyPhen in human missense studies

Twelve of the 250 cataloged papers used SIFT predictions directly. Ten of those also used PolyPhen. The studies used the predictions to count variants, construct gene-test masks or interpret particular substitutions. The table records the decision each study made from those annotations. [Full-text sections, paragraph hashes and predictor names](literature/missense-predictors/SOURCE-ROLES.json)

| Study | How the researchers used the predictions |
| --- | --- |
| P041 · Indigenous Australian genomes | Requested both scores and predictions from VEP for amino-acid substitutions in masked and unmasked data. The per-individual count in Figure 1e included homozygous nonreference sites with SIFT **< 0.05**. The study also compared the functional annotations across populations. [Paper](https://doi.org/10.1038/s41586-023-06831-w) |
| P074 · Aortic stenosis | Prioritized genes using protein-coding variants in LD (r² > 0.8) with lead variants. A missense variant qualified as damaging if **either** SIFT called it deleterious **or** PolyPhen-2 called it probably damaging. Protein truncation also qualified. [Paper](https://doi.org/10.1038/s41588-025-02417-6) |
| P127 · Meta-analysis of gene-based tests | Used five predictions for canonical-transcript missense masks. SIFT supplied one vote, PolyPhen2 HDIV and HVAR supplied one each, and LRT and MutationTaster supplied the other two. All five deleterious calls defined the deleterious mask. At least one defined the possibly deleterious mask. The authors also describe zero-vote variants in their all-missense category. [Paper](https://doi.org/10.1038/s41588-025-02390-0) |
| P152 · UK Biobank association yield | Assigned a 0–5 score to missense variants in canonical protein-coding transcripts using SIFT, PolyPhen2 HDIV, PolyPhen2 HVAR, LRT and MutationTaster. The definitions were five votes for likely deleterious, at least one for possibly deleterious, and zero for likely benign. [Paper](https://doi.org/10.1038/s41588-024-01930-4) |
| P154 · DeepRVAT | Used both predictors as features. The STAAR comparison required **both** a deleterious SIFT call **and** a probably damaging PolyPhen2 call for disruptive missense variants. For alternative burdens, the authors took the **minimum SIFT score** across an individual's variants in each gene. [Paper](https://doi.org/10.1038/s41588-024-01919-z) |
| P172 · MAX overgrowth disorder | Compared predictions for the recurrent de novo MAX p.Arg60Gln variant. Figure 1C reports agreement across SIFT, PolyPhen2, CADD, REVEL and Grantham. [Paper](https://doi.org/10.1016/j.ajhg.2023.11.010) |
| P180 · Armenian population genetics | In 36 modern samples, SIFT called 12,172 variants damaging or potentially damaging and PolyPhen called 10,442, including 7,472 shared calls. The authors also reported a PolyPhen score of 0.998 for a novel MEFV missense variant. [Paper](https://doi.org/10.1016/j.ajhg.2024.10.022) |
| P192 · TBX15 abdominal obesity variant | Looked up SIFT in VEP for rs10494217. ENST00000369429 had a deleterious call and ENST00000207157 had a low-confidence deleterious call. [Paper](https://doi.org/10.1016/j.ajhg.2024.10.001) |
| P196 · LDB1 neurodevelopmental phenotypes | Used SIFT alongside CADD, REVEL, AlphaMissense and PrimateAI to assess missense variants. The methods list the tools without specifying a joint voting threshold. [Paper](https://doi.org/10.1016/j.ajhg.2026.05.012) |
| P197 · MARK2 neurodevelopmental phenotypes | Included missense variants that at least **three of four** predictors called deleterious. The four were PolyPhen2, SIFT, CADD and REVEL. [Paper](https://doi.org/10.1016/j.ajhg.2024.09.006) |
| P204 · Allelic-series association tests | Assigned damaging missense calls only when SIFT was deleterious and PolyPhen was probably or possibly damaging. The benign category required tolerated SIFT and benign PolyPhen. Both SIFT categories included low-confidence calls. The authors retained the most severe consequence per variant–gene pair. [Paper](https://doi.org/10.1016/j.ajhg.2025.09.012) |
| P222 · PRKCI and orofacial clefts | Used SIFT, PolyPhen-2 and AlphaMissense to assess rare protein-altering PRKCI variants. Figure 1B colors each variant by how many of the three predictors called it damaging. Table 1 reports the individual scores alongside separate functional assay outcomes. [Paper](https://doi.org/10.1016/j.ajhg.2025.08.008) |

P091 evaluated REVEL for FGFR variants and named SIFT and PolyPhen while explaining the composition of that ensemble. This accounts for the additional mention of each predictor in the source census. [Paper](https://doi.org/10.1038/s41588-025-02431-8)

## Using these annotations in OmicsMatic

Use `variant-db` and `variant-annotate` with a pinned local annotation table, or request score and prediction together in the existing VEP adapter by setting both `sift` and `polyphen` to `b` for a supported human cache. The qualified Ensembl 105 GRCh38 cache reports SIFT 5.2.2 and PolyPhen 2.2.2. The reviewed articles give no explicit patch release for the predictors themselves. [Variant annotation commands](vignettes/variant-followup.md) · [VEP runtime, options and cache editions](vep-tools.md)

**Warnings and required actions.** Keep genome build, REF and ALT alleles, transcript, predictor model, confidence and annotation release with each score. For P127 and P152, obtain both HDIV and HVAR annotations before counting the five votes. For P192, retain both transcript rows. Leave an unavailable score missing. For an unavailable VEP runtime or cache, follow the named prerequisite in the run's `WARNINGS.md` and repeat the analysis in a fresh output directory. This catalog review establishes how researchers used scores. Historical cohort reruns and fresh standalone SIFT or PolyPhen model predictions remain unverified. [VEP status and recovery](vep-tools.md)

## Checks against the published score tables

The existing OmicsMatic 0.4.1 `variant-db` and `variant-annotate` commands were tested against the original supplementary workbooks. Each lookup had to return every reported annotation for each queried allele, including repeated rows. Each study also had a control with an alternate allele absent from its table. [Recorded inputs, checksums and results](literature/missense-predictors/LOOKUP.json) · [Replay script](../tools/literature/missense_predictors_lookup.py)

| Published Table S3 | What the lookup recovered |
| --- | --- |
| P222 · PRKCI | All 73 rows for 49 GRCh38 alleles on transcript NM_002740.6 agreed field by field. The lookup preserved SIFT, PolyPhen and AlphaMissense scores and the AlphaMissense class. The sheet contains three missing SIFT values, three missing PolyPhen values and four missing AlphaMissense scores. The absent alternate allele returned `not_found`. [PRKCI Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12510259.2/mmc2.xlsx) |
| P180 · MEFV | The worksheet contains 1,878 observations of 171 distinct reported alleles and intervals. Java returned all 31 score-bearing rows for nine SNVs, with the original confidence labels intact. These include the novel C>G substitution with SIFT 0 and PolyPhen 0.998 at GRCh38 chr16:3256389. A different alternate allele at that position returned `not_found`. All eight named scored alleles matched Ensembl's GRCh38 coordinates and alleles. The paper used GRCh38 for medical genomics and hs37d5 for a separate population analysis. [MEFV Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc4.xlsx) · [Study methods](https://doi.org/10.1016/j.ajhg.2024.10.022) |

The two reusable reference tables contain distinct allele annotations. The private GCS manifest records the exact object generation, size, checksum and restore command for each. [Reference recovery](literature/missense-predictors/REFERENCE-GCS.json)

**Interpretation limits.** The MEFV worksheet lacks both scores for 1,847 rows. Its published interval and dash-style indel representations are retained in the variant-only reference table. Use the nine scored SNVs for the verified lookup. The paper's genome-wide counts require its genome-wide annotations. For PRKCI, the verification covers the score cells and their multiplicities. The predictor voting thresholds and functional assay outcomes were outside this lookup check.

To replay the check with Python 3.9 or later and `openpyxl`, supply a packaged JAR and a new output directory. The script reads the source workbooks in memory, verifies their SHA-256 digests, and queries the Ensembl variation service for the GRCh38 and GRCh37 coordinate checks.

```sh
python tools/literature/missense_predictors_lookup.py --jar /path/to/omicsmatic.jar --work /path/to/new-directory
```
