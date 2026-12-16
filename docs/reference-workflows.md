# Human reference panels and cohort selection

The Java commands below operate on prepared data. See the paper guides for [LDlink and LDlinkR](literature/reference-workflows/LDLINKR.md), [cBioPortal](literature/reference-workflows/CBIOPORTAL.md) and [MACS2 and the ArchR consensus](literature/reference-workflows/MACS2.md). Select the study release and verify the reference population, assembly, sample inclusion and input order before interpreting a comparison.

## Effective tests for interaction eQTLs

[R043](https://pmc.ncbi.nlm.nih.gov/articles/PMC13441992/) estimated effective counts per gene, multiplied nominal interaction P values by that count and adjusted the lead signals across genes. Use the same filtered cis variants as in the association test. One file represents one gene. The first column is `variant` followed by one column per sample, with a unique header for each. Supply complete variable dosage rows in genomic order. Reject or resolve missing and monomorphic variants upstream. Document your decisions. The command preserves the supplied variant order.

```sh
java -jar omicsmatic.jar study-stats eigenmt --input region.tsv --window 200 --variance 0.99 --out count
java -jar omicsmatic.jar study-stats eigenmt-adjust --input nominal.tsv --out adjusted
```

The calculation follows [tensorQTL's eigenMT implementation](https://github.com/broadinstitute/tensorqtl/blob/890f32977f36d7e5be2d0820c7f382764617b553/tensorqtl/eigenmt.py). Center each variant and estimate a Ledoit–Wolf covariance in consecutive windows. Convert it to a correlation matrix, order eigenvalues from largest to smallest and count the values needed for the stated variance fraction. Sum over windows. Check `windows.tsv` for row ranges, shrinkage and variance explained. The defaults match the cited implementation. The paper leaves the precise settings unspecified.

Join each count to its gene's association results. Supply `gene`, `variant`, `nominal_p` and `effective_tests` for every test in the relevant family. Retain nonsignificant genes. Java checks count consistency, selects the smallest nominal P value within each gene, caps the product at one, then applies Benjamini–Hochberg across genes. The output gives the selected variant, nominal P, count, `emt_p` and `bh_p`. The first variant wins a tie in nominal P. The significance threshold in R043 was 0.05.

## Maximum unrelated set

[R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) used PC-AiR and PC-Relate to estimate structure and relationships before selecting a maximum unrelated set with PRIMUS. This command implements the [size objective](https://primus.gs.washington.edu/primusweb/res/documentation.html) on an already estimated graph. Supply a roster with column `id` including singletons, and pair data with `id1`, `id2` and `degree` for the third-degree rule.

```sh
java -jar omicsmatic.jar study-stats unrelated --roster roster.tsv --input pairs.tsv --degree 3 --out unrelated
```

An integer degree from zero through three creates a conflict in this example. For continuous estimates use `--threshold X` with a `relatedness` column. Values strictly above X create a conflict. Match X to the estimator. Unlisted pairs count as unrelated. Include every qualifying relationship. Any qualifying row excludes the pair even if another row disagrees.

Java solves each connected component by exact search, keeping isolates and applying the leaf rule before branching. Reported membership can differ between equally large solutions. `results.tsv` contains selection flags and conflict counts. `components.tsv` summarizes components of two or more people. The default search limit is one million states across all components. When that limit is reached, review the graph or increase `--max-states`. The command fails without reporting a partial solution. Trait priorities, pedigree inference and relationship estimation are outside its scope.

## Verification and remedies

Run `Rscript --vanilla tools/literature/reference_workflows/check_reference.R omicsmatic.jar new-directory` with Java and base R available. The [independent controls](../tools/literature/reference_workflows/check_reference.R) use seeded data. The comparison covers 21 windows, adjustments for 60 genes and 100 networks with nine vertices each. Exhaustive enumeration agreed with Java on the optimum of every network, with 438 retained out of 901 including one isolate. JUnit also checks every labeled graph on five vertices. Original participant genotypes and family networks were unavailable for these two studies, so these checks establish numerical and selection behavior only.

**SKIP3** means the command needs a file, runtime or other prerequisite. Supply the named input or install the dependency where permitted. Keep restricted analyses skipped until you have access. **FAIL2** means the analysis failed. Check the supplied columns and values, confirm the release, correct the error and choose a fresh output directory. Read `WARNINGS.md` and the run status before using results. Each study guide documents which comparisons use public measurements and which require additional inputs.
