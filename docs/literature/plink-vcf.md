# Convert PLINK arrays to VCF

`plink-tools --task vcf` writes unphased VCF 4.2 from a human SNP-major BED file. It runs in Java and streams packed calls one marker at a time. It can use separate BIM, BED and FAM paths or a single prefix.

**The outputs contain sample identifiers and genotypes. Keep them private.** Verify the sample roster and variant orientations before sharing or analyzing an export. Every record carries the PLINK provisional reference flag `PR`. This command never checks a genome FASTA. Coordinates stay in the input assembly.

## Run the exporter

For the study modes, use the original [UK Biobank Resource 1955](https://biobank.ndph.ox.ac.uk/ukb/refer.cgi?id=1955) or its [verified nine-column extract](plink-vcf/REFERENCES.json). The examples use the compressed extract, GRCh37 arrays and new output directories. Replace the JAR and input paths as necessary.

```sh
java -jar omicsmatic.jar plink-tools --task vcf --help
java -Xmx2g -jar omicsmatic.jar plink-tools --task vcf --mode r047 --bed calls.bed --bim sites.bim --fam people.fam --ukb-qc markers.txt.gz --genome-build GRCh37 --out concordance
java -Xmx2g -jar omicsmatic.jar plink-tools --task vcf --mode r036 --bfile array --ukb-qc markers.txt.gz --genome-build GRCh37 --out phasing
java -jar omicsmatic.jar plink-tools --task vcf --mode keep --bfile array --sample-id iid --layout combined --chr-style numeric --genome-build GRCh37 --out ordered
```

| Mode | Reference allele | Markers and filenames |
|---|---|---|
| `keep` | BIM A2, preserving input allele order | All chromosomes. Defaults to `genotypes.vcf`. |
| `major` | More frequent allele among founders, retaining A2 for ties or no observations | Same output choices as `keep`. |
| `r047` | Resource 1955 `allele1_ref`, equivalent to explicitly setting PLINK A2 | Omit XY. Use IID and split files such as `chr1.vcf`, `chrX.vcf`, `chrY.vcf` and `chrM.vcf`. |
| `r036` | Founder major allele, an explicit reconstruction of default PLINK behavior | Retain `in_Phasing_Input=1` on autosomes and X. Split by chromosome, e.g. `1.vcf` and `23.vcf`. |

For ordinary arrays declare `--genome-build GRCh37` or `GRCh38`. Use `--layout split` to recode each chromosome independently, or `combined` for one PLINK invocation. Numeric chromosome codes 23, 24, 25 and 26 mean X, Y, XY and MT. Use `--chr-style chrM` for labels beginning with `chr`. Sample choices are `fid-iid` (default FID and IID joined with an underscore), `fid` or `iid`. The requested output labels must be unique. R047 fixes both label choices and both study modes require separate chromosome outputs.

Supply six-field FAM and BIM records. Keep the BED rows in BIM order, grouped by chromosome and sorted by base position. Use unique marker IDs and distinct uppercase DNA alleles. The study modes match BIM IDs to `rs_id` and verify both coordinates and the unordered allele pair. A mismatch requires review. The exporter never infers a complement or normalizes an indel. When REF moves from A2 to A1, both homozygous codes change with it. Missing and heterozygous calls remain distinct.

## Inspect the result

* `markers.tsv` records every BIM row, its disposition, output filename, REF and ALT and the BIM allele used as REF. Inspect `OMIT_XY`, `OUTSIDE_R036` and `NOT_PHASING_INPUT` before downstream use.
* FAM sex code 1 determines male X calls. The founder count uses a single copy on male X, male Y and MT and excludes nonmale Y. In an ordinary recode PLINK emits one allele on male X and Y, two on nonmale X, XY, autosomes and MT. Heterozygous male X/Y calls or nonmissing nonmale Y calls trigger diploid output for X/Y across that invocation. Review `WARNINGS.md` and check pseudoautosomal coding. No genotype is silently reset.
* R036 originally filtered after conversion. The exporter preserves the chromosome end and evaluates X ploidy **before** the phasing filter. Contig lengths are last source position plus one, following PLINK. They are unsuitable as authoritative chromosome sizes.
* **SKIP3** indicates an absent file or an empty selection. Restore the inputs and check the study filter. **FAIL2** indicates invalid options, calls or metadata. Review the named record, build and sample IDs. Retry with a new output directory. Neither outcome publishes a partial VCF.

## Paper evidence and limits

[R047, Supplementary Note 3, UK Biobank Array Data Preparation](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describes retaining the allele order, overriding the PLINK A2 allele from the marker QC table, using individual IDs and excluding XY. The verifier reconstructs [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/data) options `--recode vcf-iid --output-chr chrM --keep-allele-order --a2-allele qc.vcf 4 3 '#'` from this description. Use [gwas-liftover array-vcf](array-liftover.md) for the GRCh38 conversion. Check the rejected and flagged markers, then sort, compress and index before using [non-reference discordance](sevenbridges-nrd.md). Hosted Seven Bridges and RHEO execution still require authorized private access.

[R036, UK Biobank genotype processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC12527933/) identifies PLINK 1.90b5 and a subsequent phasing selection using Resource 1955. Its exact identifier and allele settings are unspecified. We used the default FID_IID labels and founder-major orientation. The public table gives exactly the reported 670,741 autosomal sites and 16,601 X sites. Another 1,239 phasing-flagged XY sites fall outside those chromosomes. The command implements the selection directly. It performs no phasing or parent-of-origin inference.

[Verification results](plink-vcf/RESULTS.json) compare all 805,426 public marker records with 11 simulated individuals. Across the R047 and R036 exports the checks compare 804,069 and 687,342 VCF records respectively, including all 16,405,521 genotype fields, sample headers and contig definitions. The two runs overlap. The study participants' genotypes were unavailable. The historical [14 November 2017 source](https://github.com/chrchang/plink-ng/tree/b15c19f9a0900db1da5e1d595e1c86186c5bb633/1.9) was compiled without LAPACK for a separate comparison of R036 sample headers and records. This does not establish the exact binary used in the study.

## Reproduce the comparison

The exporter does not require Python or PLINK. For independent validation, use Python 3, a local PLINK 1.9 executable and a new test workspace. The verifier generates synthetic calls and checks unphased genotype fields, reference assignments, site selection, sex chromosome behavior, retained contig lengths, sample naming and negative cases. File date, source banner and header descriptions vary by writer. Optionally add `--plink-2017 PATH` for the historical comparison.

```sh
python tools/literature/plink_vcf/reference.py --out markers.txt
python tools/literature/plink_vcf/verify.py --jar omicsmatic.jar --markers markers.txt --plink PATH_TO_PLINK --work verification
```

The first command checks the public file's size and digest before extracting fields. Add `--table ukb_snp_qc.txt` to use a local copy. The verifier also accepts the restored `markers.txt.gz`. Allow several GB of free space for the comparison. Full-cohort text exports can require substantially more.
