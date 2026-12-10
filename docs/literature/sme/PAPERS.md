# P242 · Sparse marginal epistasis

Run SME with the [Java implementation](NATIVE.md) or either [original R edition](ORIGINAL.md). To prepare a new partner set, follow the [mask guide](MASK.md).

The authors tested whether a focal SNP's interactions with an externally defined set of genetic partners explain quantitative-trait variation. Their linear mixed model estimates additive, interaction and residual variance. The reported statistic concerns the interaction component. The archived R code calculates its one-sided normal P value as `1 - pnorm(VC / SE)` and its proportion of variance explained (PVE) as the signed component divided by the sum of the three estimates. Screening all 250 frozen full texts identified one applied SME study. P219 uses the same acronym for a SNP–methylation–expression mediation model. [P242 article](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Source-role audit](STUDY-SOURCE-ROLES.json)

## Published UK Biobank results

P242 reports 349,411 White British participants and 543,813 genotyped variants. One analysis used a mask of 4,952 variants overlapping erythroid DNase I hypersensitive sites after conversion to hg19. Another used trait-specific GWAS variants. The authors also reported unmasked SME and a separate univariate mvMAPIT comparison at selected hits. The latter used 10,000 participants. The original Zenodo release contains eight genome-wide SME files and the source of `sme` 0.0.1. The controlled individual-level UK Biobank inputs were unavailable for historical reanalysis. [Study release](https://doi.org/10.5281/zenodo.15733563) · [mvMAPIT comparison](../mvmapit/PAPERS.md)

| Released table | Trait and mask | Variant rows | Missing P | P < 5 × 10⁻⁸ |
| --- | --- | ---: | ---: | ---: |
| S4 | MCH, DHS | 543,813 | 0 | 7 |
| S5 | MCHC, DHS | 543,813 | 0 | 0 |
| S6 | MCV, DHS | 543,813 | 0 | 2 |
| S7 | HCT, DHS | 543,813 | 0 | 0 |
| S8 | Height, GWAS | 543,813 | 6,787 | 1 |
| S9 | MCH, GWAS | 543,213 | 2,816 | 0 |
| S10 | Urate, GWAS | 543,413 | 7,887 | 1 |
| S11 | Vitamin D, GWAS | 543,813 | 0 | 0 |

All 4,349,504 released rows were checked. The eight files span seven traits, because MCH was tested with both masks. Across files the same variant IDs retain the same chromosome and position. The union contains 543,813 loci, of which 542,813 appear in all eight files. S9 omits 600 and S10 omits another 400. These omissions are separate from explicitly missing P values. Every released PVE is finite. The public summary columns contain no alleles, so strand or effect-allele correspondence cannot be checked from them. [Full file audit and digests](STUDY-GENOMEWIDE.json)

**One printed PVE differs from the deposited result.** Table 2 gives an MCH PVE of **0.008** for rs441460 at chr6:25548288. Table S4 gives **0.00980177091311038**, which rounds to 0.010 at the printed precision. Both sources agree on this variant's P value of 1.20 × 10⁻⁸. All 11 significant trait–SNP–mask records agree with Table 2 or S3 on identity, location and displayed P value. Ten of 11 PVEs round to the printed value. None of the 11 corresponding unmasked P values crosses the genome-wide threshold. [Printed and full-precision values](STUDY-LEADS.json)

## Software validation

The paper's archived source has five numerical tests covering 200 simulated individuals, 100 polymorphic SNPs, one or ten focal loci, two chunk sizes, and two mask configurations. All 20,000 PLINK genotypes agree with both of the authors' independent text representations. Unique FIDs and their order agree for all 200 individuals. The archived phenotype repeats FID as IID, while the FAM file uses IID 1 throughout. Select `--sample-key fid` for this fixture. [Input files and identifiers](STUDY-SIMULATION-PANEL.json)

**The historical masked test passes despite individual target discrepancies.** All ten original `testthat` assertions passed across 246 hard-coded variance-component and standard-error values. The two masked tests apply tolerance 0.1 to the data frame. In each, all 30 individual variance-component estimates differ from their hard-coded targets by more than 10⁻⁶. At rs3, the expected interaction variance is 0.232245 and the original package returns 0.03077082936. The largest individual absolute difference is 0.20147. All unmasked VC targets agree within 5 × 10⁻¹⁰ and all standard errors within 5 × 10⁻⁹. The measured original R and Java results agree in both masked cases. [Per-case targets and differences](STUDY-QUALIFICATION.json)

We additionally evaluated all 100 SNPs under three conditions. The source's `test.h5` includes every other SNP as a partner, so masked and unmasked results agree for all loci. Its separately supplied `test_ld.h5` excludes ten candidate indices per locus. There are 89 remaining partners at 85 loci and 90 at 15 loci. All 100 interaction P values change, by up to 0.183. The original R and Java routines agree on the resulting values. Identical seeded projection vectors are needed for a comparison to the stochastic R estimates. [Numerical qualification](STUDY-QUALIFICATION.json)

An independent comparison used a measured basal hematology phenotype in heterogeneous-stock mice. The public QTL source contains 2,002 animals and 10,168 markers. Matching the recorded MCV residual to unique animal IDs yielded 1,457 observations. Chromosome 19 provided 220 markers, 86 with complete genotypes and 78 meeting the prespecified minor-allele frequency floor of 0.05. Ten evenly spaced markers in this ordered set were evaluated with all 78 as background. All 113,646 selected diploid calls were redecoded after writing the bounded PLINK file. This phenotype is the deposit's already adjusted MCV residual. The mouse analysis tests agreement between software implementations and has no role in the UK Biobank hit count. [Original public mouse data and authors](https://doi.org/10.5522/04/24114471.v1) · [Mouse panel construction](STUDY-MOUSE-PANEL.json)

The nine scenarios produced 27 packaged runs and 18 independent R fits across the archived `sme` 0.0.1 and CRAN `smer` 0.0.3. Variant identity, index, coordinate and component order were checked before comparing interaction summaries and all three components. The 22,464 numeric comparisons cover P, signed PVE, variance estimate and standard error across the direct releases and packaged commands. The largest absolute P difference was 5.45 × 10⁻¹⁵. After the original adapter’s sample-ID safeguard was added, all 27 cases were rerun and all 54 numerical output tables matched the earlier package byte for byte. [Qualified package digest, field-wise errors and source expectations](STUDY-QUALIFICATION.json)

## Reproduction

Restore the paper ZIP, XML, supplement and the public five-member mouse QTL ZIP using the exact generation-specific commands in the reference receipt. The mouse ZIP contains the five original QTL files distributed by Richard Mott and colleagues under CC BY-SA 4.0. It omits the separate expression datasets from the larger upstream archive. The SME package installers and projection-vector exporter are documented alongside their source and dependency pins. [Reference and license records](STUDY-REFERENCES.json) · [Original package instructions](ORIGINAL.md)

In the following commands, `STAGE` is a fresh analysis directory, `REPO` is this checkout, `JAR` is the built artifact, and `LIB001` and `LIB003` are the installed original package libraries. Set `R_LIBS` to their shared dependency libraries. `VECTORS` is the executable compiled from `tools/literature/sme/trace_vectors.cpp`. Set `JAR_SHA` to the digest in the numerical qualification receipt. The printed-table check requires PyMuPDF 1.26.4.

```bash
set -eu
S="$REPO/tools/literature/sme"
cd "$STAGE"
python3 "$S/study_prepare.py" --archive supplement-v0.0.2.zip --out fixture
python3 "$S/study_mouse.py" --bundle HSmice-QTL-v1.zip --out mouse
"$VECTORS" fixture/test.fam 123 10 > fixture-vectors.tsv
"$VECTORS" mouse/mcv.fam 123 10 > mouse-vectors.tsv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R_LIBS_USER="$LIB001" Rscript --vanilla "$S/study_direct.R" . sme ref001
R_LIBS_USER="$LIB003" Rscript --vanilla "$S/study_direct.R" . smer ref003
python3 "$S/study_package.py" --stage . --jar "$JAR" --jar-sha256 "$JAR_SHA" \
  --vectors fixture-vectors.tsv --r001 "$LIB001" --r003 "$LIB003" --out packaged
python3 "$S/study_compare.py" --stage . --packaged packaged \
  --vectors fixture-vectors.tsv --out STUDY-QUALIFICATION.json
python3 "$S/study_aggregate.py" --archive supplement-v0.0.2.zip \
  --reported "$REPO/docs/literature/mvmapit/STUDY-REPORTED.json" --out STUDY-GENOMEWIDE.json
python3 "$S/study_printed.py" --xml PMC12461027.xml --pdf supplement.pdf \
  --audit STUDY-GENOMEWIDE.json --out STUDY-LEADS.json
```
