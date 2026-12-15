# Upstream checks for GWAS imputation workflows

The stock and cumulative OmicsMatic JARs produced the same scientific results for indexed BGEN selection, SHAPEIT4 phasing and phase evaluation, parental-dosage encoding, and imputation-quality summaries. The archived comparison contains package hashes, study marker selections, genotype counts, phase accuracy and numeric errors. [Aggregate comparison](UPSTREAM-VALIDATION.json)

**Original IMPUTE5 analysis skipped.** The host had no authorized IMPUTE5 executable. Each package returned exit code 3 for requested releases 1.1.4, 1.1.5 and 1.2.1, wrote the recovery action in `WARNINGS.md` and produced no imputed genotypes. To run the HMM, obtain the release under its applicable terms, supply it locally with `--executable` and retry in a new output directory. The downstream checks below use public measurements or the authors’ released THORIN encoder. [Official software](https://jmarchini.org/software/) · [IMPUTE5 licence](https://jmarchini.org/licence/)

## BGENIX 1.1.7 at the R003 telomere length locus near TERT

R003 reports using BGENIX 1.1.7 and QCTOOLS 2.0.8 to construct an LD reference for conditional signal selection from 50,000 randomly selected UK Biobank non-Finnish Europeans. The authors describe a separate set of 50,000 women for chromosome X. Individual-level UK Biobank data require access. For this independent test, Supplementary Tables 5 and 6 provided 25 distinct identifiers at locus 166, including the TERT sentinel rs7705526 at GRCh38 5:1285859. [Paper, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/41588_2024_1884_MOESM4_ESM.xlsx)

The replay downloaded the public IGSR high-coverage chromosome 5 records within 10 kb of the sentinel and at all 25 reported positions. It kept the 3,202 observed participants and all 1,028 biallelic records in those intervals. At 20 positions the build, position and unordered allele pair matched the workbook, allowing the study identifier to be attached. Five unmatched identifiers are listed in the aggregate comparison. The workbook includes one coordinate-style identifier. The prepare script preserved reference allele direction and exported 16-bit BGEN layout 2 with PLINK 2. A second indexed download and conversion reproduced the entire BGEN SHA-256. [IGSR source VCF](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr5.filtered.SNV_INDEL_SV_phased_panel.vcf.gz) · [Preparation script](../../../tools/literature/imputation_workflows/prepare_r003.py)

The independent original was BGENIX 1.1.7, distributed under the Boost Software License 1.0. Its executable SHA-256 was `8fb16ccc31a3bd2f4650a29b4df035fc4997f06708f6266857e4a53a564bdaa1`. The direct executable listed and extracted from the Java-generated SQLite index. Java also listed and extracted from the original index. All 13 selections matched field order, chromosome/position, alleles, offsets and sizes. Every extracted BGEN matched the original byte for byte, including sample identifiers and variant probability blocks. [Original BGENIX source archive](https://github.com/huntdatacenter/rbgen/releases/download/1.1.7/bgen-1.1.7.tar.bz2) · [Original Linux package](https://anaconda.org/conda-forge/bgenix/files) · [Comparator](../../../tools/literature/imputation_workflows/check_bgenix.py)

| Measured panel selection | Variants |
| --- | ---: |
| All | 1,028 |
| Study identifier list | 20 |
| Inclusive interval | 7 |
| One identifier plus a disjoint range | 2 |
| Same inclusion with one identifier excluded | 1 |
| Study identifiers with one range excluded | 19 |
| All with the seven-marker range excluded | 1,021 |
| Unmatched identifier | 0 |

The additional four-record control reused real probability blocks with deliberately reordered and duplicate variant keys. All three occurrences of a duplicate identifier survived selection. Chromosome `10` preceded `2` under text ordering. Ranges and identifiers form a union for inclusion. Any supplied exclusion removes a matching record. An empty selection kept the sample block. Pairing a BGEN with the index from the other input returned exit code 2 and an instruction to rebuild the index. There was no partial extracted BGEN. This comparison addresses indexed variant selection. Participant sampling and LD estimation in the original UK Biobank study remain separate operations.

```sh
python3 tools/literature/imputation_workflows/prepare_r003.py --out prepared-r003
python3 tools/literature/imputation_workflows/check_bgenix.py \
  --input prepared-r003/reference.bgen --rsids prepared-r003/reported-rsids.txt \
  --original /path/to/bgenix --jar /path/to/omicsmatic.jar --out r003-check
```

## SHAPEIT4 phasing and evaluation on public human genotypes

The R040 paper reports SHAPEIT4 4.1.2. The R042 supplement reports 4.2.2. Independent tests used public chromosome 22 genotypes with matching array loci over GRCh38 chr22:30000001–31000000. One design had 167 people and 191 Asian Screening Array markers. The second had 156 people and 218 UK Biobank array markers. Parental genotypes were withheld from fitting, providing independent transmission-informative checks for 50 and 57 offspring. Separately, predictions were compared with released phase in 104 JPT and 91 GBR individuals. These data permit a numerical check of the software at measured sites. They do not establish the original study cohort’s phasing accuracy. [R040 reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf) · [R042 supplementary note](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM1_ESM.pdf) · [SHAPEIT4 manual](https://odelaneau.github.io/shapeit4/)

For six seeded original runs with one requested thread, every packaged phased genotype agreed with its matching direct run. All 12 independent evaluations agreed on informative heterozygotes, phase blocks, switch opportunities and switch errors. Runs had 68–73 switch errors against transmitted phase on the ASA design and 31–36 on the UKB-chip design. Release and seed changed some phase calls. [Per-run denominators and rates](UPSTREAM-VALIDATION.json) · [Original-versus-packaged comparator](../../../tools/literature/imputation_workflows/check_phase_and_dosage.py)

Both disjoint chip panels were also merged. An independent bcftools 1.19 merge and explicit exact-allele rules verified 122,417 calls for 379 union variants and 9,690 calls for 30 intersection variants across 323 people. The union included 56,512 missing calls where a chip did not supply a genotype. SHAPEIT4 4.1.3, seed 4103, agreed exactly with the package for all 379 phased variants in the union. This third edition qualifies an additional supported runtime. [Joint-input comparator](../../../tools/literature/imputation_workflows/check_joint_inputs.py)

```sh
python3 tools/literature/imputation_workflows/check_joint_inputs.py \
  --phase-input chip-panels --executable /path/to/shapeit4/4.1.3/bin/shapeit4 \
  --jar /path/to/omicsmatic.jar --out joint-check
```

## THORIN parental dosage and published GEL measurements

The released R036 THORIN encoder was run directly with BioPython 1.85 and NumPy 1.26.4. The observed-genotype control used 103 European 1000 Genomes targets independent of the 400-person reference. It supplied two Minimac4 haplotype dosages as the two AP values and site R² as the quality input. Assignment probabilities cycled through 0, 0.2, 0.5, 0.8 and 1, with ten assignments omitted to test the authors’ default of 0.5. No true parental labels or controlled R036 imputation outputs were available. [R036 released encoder](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/pipeline/step5_encode_parental_haplotypes/src/encode.py)

Both packages matched the direct encoder’s GT, DS and all three GP components for the maternal, paternal and differential dosage outputs in each filter mode. Maximum DS and GP errors were zero. The unfiltered control supplied 3,269 sites and 336,707 sample calls per output. The strict paper and inclusive tutorial rules each retained 914 sites and 94,142 calls per output on this particular input. Homozygous genotypes yielded missing differential dosage in 303,677 unfiltered calls and 69,457 calls under each filter. The source’s reported IMPUTE5 release and biological parent-of-origin accuracy require separate evidence. [Numerical comparison](UPSTREAM-VALIDATION.json)

The reference-panel provider released 7,154 association rows across four traits and two panels. A direct decimal-arithmetic comparison read Supplementary Tables 6 and 7 and checked 57,232 original fields, all 7,154 row dispositions, and 135 values across 15 summary groups at each INFO threshold (0.3, 0.8 and 0.9). The rows contained 5,281 distinct chromosome-position-ordered-allele keys. At 0.8, there were 7,106 rows above threshold, 48 below and zero equal. These values describe published association rows. Estimating the accuracy of genome-wide imputation requires truth genotypes. [Provider Supplementary Table 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387190.1/41588_2024_1868_MOESM3_ESM.xlsx) · [Table 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387190.1/41588_2024_1868_MOESM4_ESM.csv)

```sh
python3 tools/literature/imputation_workflows/check_phase_and_dosage.py \
  --jar /path/to/omicsmatic.jar --phase-input chip-panels --shapeit-runtimes /path/to/shapeit4 \
  --encoder-input prepared-haplotype-probabilities --encoder /path/to/THORIN/encode.py \
  --encoder-python /path/to/encoder-python --gel-table6 table6.xlsx --gel-table7 table7.csv \
  --out phase-and-dosage-check
```

The chromosome 22 replay expects each chip panel under `ASA` or `UKB` with indexed `target.vcf.gz`, `parents.vcf.gz` and `release.vcf.gz`. The encoder uses `assignments.tsv` and `prefiltered.vcf.gz`, `paper.vcf.gz`, `tutorial.vcf.gz` from the same ordered probabilities. All comparators use a new output directory. The BGEN preparation and check require Python 3.11 or later, bcftools, PLINK 2 and original BGENIX. The phasing checks additionally require the indicated SHAPEIT4 executables and indexed inputs.
