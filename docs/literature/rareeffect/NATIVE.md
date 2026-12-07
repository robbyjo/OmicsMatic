# Native genotype preparation, scoring and study tables

RareEffect estimates variant effects and gene-level heritability from rare coding variation. For gene-level fitting, start with an ALT-first PLINK BED/BIM/FAM trio, the gene's SAIGE group file and the quantitative residuals or binary null-model table. The native preparation and scoring commands follow the authors' archived v1.5.2 release, commit `365deeff9149fc2b5a66da8fa3799637bcb30af3`. The separate `1.5.2` tag points to another commit and uses different scoring rules. [Publication software archive](https://doi.org/10.5281/zenodo.20933696) · [Source genotype preparation](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/R/RareEffect.R) · [Source PRS script](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/extdata/calculate_RareEffect_PRS.R)

```shell
omicsmatic rareeffect prepare --bfile coding --groups genes.group --gene LDLR \
  --samples null.tsv --mac-threshold 10 --out ldlr-prepared
omicsmatic rareeffect fit --genotypes ldlr-prepared/genotypes.tsv \
  --variants ldlr-prepared/variants.tsv --null null.tsv --gene LDLR --chrom 19 \
  --trait quantitative --out ldlr-fit
omicsmatic rareeffect score --bfile target --groups target.group --gene LDLR \
  --effects ldlr-fit/effects.tsv --out ldlr-target
omicsmatic rareeffect summary --h2 RareEffect_h2.zip --effects RareEffect_effect_size.zip --out study-summary
```

### Genotype and sample conventions

The BED input uses BIM A1 for ALT and A2 for REF. FAM IIDs must be unique. The group file has a `GENE var` row of variant IDs and a matching `GENE anno` row with `lof`, `missense` or `synonymous` labels. Group IDs missing from the BIM and other annotations are counted in warnings. The sample filter takes a tab-separated table headed `sample_id`, with optional additional columns. Preparation writes the FAM order of the intersection. The fit subsequently aligns by exact sample ID.

The source determines allele flips across the full FAM panel before restricting to the requested samples. Missing calls contribute zero before and after the flip. A tie in the full-panel allele count keeps ALT as the counted allele. Once matched to the null sample set, a site with MAF below 1% and MAC at least the threshold is retained individually. A positive MAC below the threshold enters a class-specific carrier indicator even if its subset MAF reaches 1%. An explicit `--collapse-lof true`, `--collapse-mis true` or `--collapse-syn true` instead sums the eligible class dosages for each person. This whole-class burden can exceed one. The per-variant decisions record allele flips, frequencies, missingness and the disposition of each marker.

### Reading a score

The target panel determines the flip and the strict 1% frequency cutoff. An individual ALT effect changes sign when the target dosage counts REF. Unlisted variants inherit their annotation's collapsed minor-allele effect, with zero as the fallback if that effect is also absent. An optional `--exclude-variants` file lists IDs to remove. The output gives each FAM IID's LoF, missense, synonymous and total score. The variant weight table shows the chosen effect and sign.

**Published effect allele assumption.** When using the public ZIP, supply the exact phenotype code with `--pheno`. The deposit identifies variants by chromosome, position, REF and ALT, and describes `beta` as the estimated effect. It does not identify the training effect allele in that field. The reader verifies each matched ID against the target BIM and interprets beta as an ALT effect, following the archived engine's explicit convention. Confirm the training allele before interpreting patient or cohort scores. [Deposited table definitions](https://doi.org/10.5281/zenodo.20935280)

### Reading the study summary

`genes.tsv` ranks genes within each trait by absolute signed heritability, preserving the supplied sign. It includes the three reported components, their discrepancy from the absolute total, effect-sign counts, collapsed-marker presence, and invalid PEV counts. `traits.tsv` shows the number of trait–gene records and effects. PEV quantifies uncertainty in an estimated effect. The deposit omits the subject-level data and the MAF weights used to assign each gene's sign. The summary therefore checks the supplied signed totals against the unsigned components. [Data dictionary and availability](https://doi.org/10.5281/zenodo.20935280)

**Archived PLINK reader warning.** The original SAIGE v1.5.2 reader can return the wrong genotypes if the analysis requests the first BIM marker after another marker. In the public APOC3 panel this changed five of 3,202 original scores. The adapter identifies this input order before fitting or scoring. Use the native command or regenerate an aligned BED/BIM/FAM trio with a real, unscored leading marker, then compare results. Reordering only the BIM corrupts the relationship between metadata and genotypes. [Original PLINK reader](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/src/PLINK.cpp#L194-L221)

**If the analysis is skipped or fails**, inspect the console message and the warning file under the requested output directory. Exit 3 identifies missing input or runtime. Restore the named prerequisite and rerun with a fresh output directory. Exit 2 identifies an invalid input or failed computation. Check the sample IDs, build, REF/ALT order, annotation rows and diagnostic message before retrying.
