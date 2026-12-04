# Seqminer2 indexed VCF genotype matrices

The Meta-SAIGE paper used the R package seqminer to prepare genotype matrices for the MetaSTAAR computational benchmark, including TTN and MSH6. The paper cites Seqminer2 and leaves the package version, input format and exact function unspecified. OmicsMatic provides a native Java reader qualified against `readVCFToMatrixByRange` in seqminer 9.7, a release available before the paper. [Study](https://doi.org/10.1038/s41588-025-02403-y) · [Software paper](https://doi.org/10.1093/bioinformatics/btaa628) · [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/seqminer/)

```sh
java -jar omicsmatic-0.4.1.jar seqminer2 --vcf MSH6.vcf.gz --chr 2 \
  --start 48010373 --end 48033999 --out msh6-genotypes
```

Supply a coordinate-sorted BGZF VCF and matching sibling `.tbi` index. The example interval is GRCh37. The command queries one inclusive, one-based interval and includes records overlapping its boundaries. It streams the result into `matrix.tsv` with the original chromosome:position row labels, sample order and additive GT hard calls. `variants.tsv` preserves the VCF ID and alleles for each matrix row. The manifest records the contig and interval, matrix dimensions, missing-call count, index checksum, VCF size and modification time. Add `--hash-input true` for a complete VCF checksum. This option reads the file twice to verify stability.

## Warnings and required actions

- **Missing hard calls are encoded as −9.** Convert these to your statistical software’s missing value. Inspect `WARNINGS.md` for missing calls, repeated positions or an empty interval. Match on the alleles as well as position before combining matrices.
- **Use biallelic haploid or diploid GT calls.** The command reads GT as the first FORMAT field and ignores DS. Multiallelic records, dosage-only input and unsupported ploidy cause an error. Document any upstream splitting or conversion.
- **Exit 3** means the VCF or its index is unavailable. Supply a matching pair or create the index with `tabix -p vcf calls.vcf.gz`. **Exit 2** identifies a malformed record, range, absent contig or another input/output failure. Check stderr and correct the input before rerunning.
- The original controlled biobank cohort and its exact extraction options are required to reproduce the published benchmark. This command covers indexed VCF hard calls. BGEN dosage, annotation-driven filtering and the original timing results have separate requirements.

## Validation

The packaged Java reader matched all **7,334,216 genotype cells** returned by the original R package for 2,504 public 1000 Genomes samples. TTN contributed 2,807 variants and MSH6 contributed 122. Sample IDs, ordering and position labels agreed. An independent tabix query confirmed every ID and allele. Additional comparisons exercised an empty range, a single-position range, a deletion overlapping the query, repeated positions, haploid calls, partially missing calls and conflicting DS values. [Comparison results](literature/seqminer2/QUALIFICATION.json) · [Comparison script](../tools/literature/seqminer2/qualify.R)

To repeat the comparison, restore the two named GCS generations and verify their SHA-256 values. Extract the TTN and MSH6 VCFs from the coding-gene archive, recompress them with bgzip into `indexed/TTN.vcf.gz` and `indexed/MSH6.vcf.gz`, and create a TBI for each. Install the unchanged CRAN source into a private R library. The comparison used R 4.3.3. R 4.6.2 removed compiler configuration variables that this archive’s configure script requests. Ensure zlib development headers and a linkable libz are available to the selected compiler. Run the comparison in a fresh directory. [Source and genotype recovery details](literature/seqminer2/REFERENCE-GCS.json)

```sh
R_LIBS_USER=/path/to/test-library Rscript --vanilla /path/to/qualify.R /path/to/omicsmatic-0.4.1.jar
Rscript --vanilla -e 'jsonlite::write_json(readRDS("qualification.rds"),"qualification.json",auto_unbox=TRUE,pretty=TRUE)'
```

For the unrelated mouse transcription-start resource used in the Nature study, see the [seqMINER coordinate lookup](seqminer-tss.md).
