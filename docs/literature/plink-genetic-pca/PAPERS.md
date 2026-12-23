# Genetic PCA in the paper catalog

Use the [PLINK genetic PCA guide](../plink-genetic-pca.md) to fit components on a declared panel of autosomal diploid hard calls. Specify the fitted samples and the frequency reference separately. The papers below motivate different parts of that analysis. A citation to PLINK alone leaves the genotype representation, reference population, missing-call treatment and choice of exact or approximate solver unresolved.

## PLINK 2

* [P024 · Processing of genotypes](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) merged study and 1000 Genomes genotypes on GRCh38. Before ancestry PCA the authors required MAF ≥ 0.01, HWE P ≥ 10⁻¹⁰ and variant missingness ≤ 0.01. They removed high-LD regions and pruned with a 1,000 kb window, step 10 and r² threshold 0.2. Ancestry classification was a separate step.
* [P097 · Genotyping](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/) describes Tarkin imputed biallelic genotypes and PLINK 2.00a5LM. The authors filtered the initial 1,980 participants’ data, then applied `--maf 0.05 --hwe 1E-6 --geno 0.02` to the 1,260-person proteomics subset. They computed ten components with `--pca` on the 5,461,287 retained variants. The conversion from imputed data to PLINK format does not establish a hard-call threshold.
* [P216 · Genetic validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/) used PLINK 2 for PCA in European-ancestry men. SNPRelate selected 149,605 SNPs by LD pruning. The association models used ten genetic PCs. The paper does not specify the PLINK 2 PCA solver.
* [P249 · Expression correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597824/) used PLINK 2 defaults on chromosome 1 for GEUVADIS. [Reference 70](https://doi.org/10.1016/j.cell.2022.08.004) describes high-coverage 1000 Genomes sequencing including 602 trios. The methods do not establish the exact fitted roster or frequency reference. The 386 individuals in an expression figure do not establish the PCA sample count.
* [R038 · Phenotypes and covariates quality control](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) describes ancestry components by allele-frequency and LD strata. Preserve separate panels for each stratum. A single pooled fit does not test that workflow. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM2_ESM.pdf) also describes LD-score calculation, a separate operation.

## PLINK 1.9

* [P073 · Genotype data processing and QC](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) retained imputed variants with R² > 0.8, missingness ≤ 0.05, MAF ≥ 0.05 and HWE P ≥ 10⁻⁶. The authors merged autosomal nonpalindromic AIDA genotypes with 2,504 1000 Genomes samples before PCA. They used five genotype PCs downstream. The imputation reference and the merged PCA sample set have different roles.
* [P175 · Population stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) selected variants with MAF > 0.01 and HWE P > 10⁻⁶, excluded OMIM-associated variants and removed strong LD using 50-variant windows, step 5 and r² > 0.3. Regression used the first ten PCs. The exact marker list is needed to repeat that selection.

## Distinct analysis requirements

[P045 · Pseudohaploidized data](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/) reports PLINK 1.9 `--pca` after a 10% frequency filter and `--indep-pairwise 50 5 0.4`. The ancient calls came from single reads. Confirm their coding before interpreting a diploid hard-call fit. The projection and shrinkage settings belong to a separate smartpca analysis.

[P191 · PCA and genetic relationship matrix generation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13384252/) explicitly used array BED files and PLINK 1.9 QC, then PLINK 2 **approximate** PCA for the European group. Use [seeded Java PCA](../plink-approx-pca.md) or the [original approximate workflow](../../../examples/plink-tools/PCA.md). Other ancestry groups used PC-AiR with KING-robust kinship from SNPRelate.

## Independent chromosome 1 comparison

The validation intersects the [462-person GEUVADIS expression roster](https://zenodo.org/records/15596289) with a European 1000 Genomes Phase 3 reference and finds 344 matches. These samples test the numerical implementation on public human genotypes. The panel differs from P249’s cited release and the intersection does not establish historical participant membership, expression corrections or association results.
