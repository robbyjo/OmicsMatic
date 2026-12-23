# Convert UK Biobank array VCFs to GRCh38

**Review mitochondrial coordinates, changed reference alleles and rejected markers before comparing genotypes.** The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) used CrossMap 0.2.7 after PLINK conversion. The [supplement, Note 3, UK Biobank Array Data Preparation](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) reports 1,896 unmapped variants. Our reconstruction has **1,896 non-mitochondrial and 54 mitochondrial rejections**. The supplement names chrM but does not provide the exact mitochondrial reference, chain, or rejected marker list. Retain all 54 records for review. Agreement on one subtotal cannot establish which records the authors omitted.

## Run in Java

Use the [PLINK conversion](plink-vcf.md) with `--mode r047` and the source assembly GRCh37. The command below accepts that output directory, including its non-VCF reports. For one chromosome, replace the directory with a single VCF file. Provide the source-to-target chain and an **uncompressed target FASTA with an adjacent .fai**. Use the chain and reference appropriate for your data. Never upload individual genotypes or sample labels.

```sh
java -Xmx2g -jar omicsmatic.jar gwas-liftover array-vcf --input concordance --chain hg19ToHg38.over.chain.gz --target hg38.fa --out lifted
```

The directory accepts one or more files named chr1.vcf through chr22.vcf, chrX.vcf, chrY.vcf and chrM.vcf, optionally ending in .gz. Each file must contain exactly its named chromosome. Use the same samples in the same order across files. Supply tab-separated VCF 4.x records with literal DNA alleles, GT as the sole FORMAT field, and at least one sample. Haploid and diploid calls, missing alleles, phase separators, multiple alternate alleles and repeated marker IDs are supported. Each output row keeps the original identifier, ALT, quality, filter, INFO and genotype fields.

For the index, use `java -jar omicsmatic.jar hts-tools --method fasta-index --input hg38.fa --out hg38-index` and place the resulting hg38.fa.fai alongside hg38.fa. The command checks sequence lengths, offsets and line widths. The UCSC chain reader requires 13 fields on each header and a unique numeric chain ID.

* **SKIP3** means a required file, index or array set is missing. Restore the indicated files. The Java implementation needs no Python installation. Skip the optional historical comparison if you cannot install its dependencies.
* **FAIL2** means the conversion or input checks failed. Verify chromosome labels, sample order, GT allele numbers, assembly lengths and the FASTA index. A stale index or absent reference contig for a unique hit fails the batch. Retry in a fresh directory. Only diagnostics are published on failure or skip.

## Inspect the output

For split inputs, `mapped/` and `unmapped/` each contain a VCF per chromosome. Single-file runs produce `mapped.vcf` and `unmapped.vcf`. Unmapped rows retain their original source coordinates. All mapped records preserve input order. The Java writer identifies the conversion in one metadata line and omits local path and timestamp headers from the original program. Original contig metadata may describe the old assembly or PLINK's last marker plus one. Validate the target dictionary, then [sort, compress and index](array-sort.md) before [checking concordance](sevenbridges-nrd.md).

The [original 0.2.7 VCF routine](https://pypi.org/project/CrossMap/0.2.7/) examines the half-open REF span starting at POS minus one. The Java implementation uses the same rules. See `records.tsv` for the input file, row, coordinates, hit count, chain, strand, status and review flags.

| Status | Rule |
| --- | --- |
| NO_HIT | No source block overlaps the REF span. |
| MULTIPLE_BLOCKS | Two or more blocks overlap, including adjacent blocks from the same chain. |
| REF_EQUALS_ALT | The target reference sequence equals the entire original ALT field. |
| MAPPED | One block overlaps and the target REF differs from the ALT field. |

One block may cover only part of a REF allele. Review `CLIPPED_REF` before accepting such a record. CrossMap 0.2.7 replaces REF using the target FASTA and keeps ALT and GT, including on reverse-strand projections. In a multiallelic row, one ALT allele may equal the new REF. Review this flag and every change of orientation or reference before further analysis. In mixed single-file inputs, chromosome labels keep their chr prefix from the first prefixed row onward, including when that row was rejected. These rules are specific to the historical profile. See the [other CrossMap editions](CROSSMAP_WORKFLOWS.md) and [GWAS allele harmonization](gwas-liftover.md) for their separate contracts.

### Mitochondrial check

[UCSC explains](https://genome.ucsc.edu/FAQ/FAQgenes.html) that the original hg19 chrM differs from the GRCh37 reference represented by hg19 chrMT. The supplied hg19-to-hg38 chain projects a 16,571-base chrM onto a 16,569-base sequence. Check the reference accession used for the input genotypes.

`mitochondrial.tsv` compares each original REF with the sequence at its **unchanged** position on target chrM, alongside the historical projection. This is a diagnostic only. It never changes a genotype, accepts a rejected marker, or substitutes a different assembly. All 265 public mitochondrial REF alleles matched at unchanged positions. The chain rejected 52 because the new REF equaled ALT and two for lack of a hit. Of 211 accepted mitochondrial rows, 136 changed REF. Confirm the source assembly independently before deciding which transformation applies.

## Validation and reproduction

The [record checks](array-liftover/RESULTS.json) use public [UK Biobank Resource 1955](https://biobank.ndph.ox.ac.uk/ukb/refer.cgi?id=1955), 11 simulated samples and [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) with the [hg19-to-hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/). After excluding 1,357 XY sites, 804,069 array markers were processed, with 802,119 accepted and 1,950 rejected. Of the accepted rows, 1,116 have one or more review flags. Counts of individual flags overlap. The comparisons cover every site and 8,844,759 simulated genotype fields, including the sample header check against the PLINK reference. This does not reproduce private cohort identities, post-lift exclusions, subsequent sorting or hosted processing.

From the repository root, prepare the reduced marker table with the [PLINK verifier](plink-vcf.md#reproduce-the-comparison). Provide the exact chain and indexed FASTA above. Use Python 3 and a fresh temporary directory. The verifier generates the array inputs, checks 22 hand-calculated fixture cases, exercises a missing file and a late invalid call, and compares every accepted and rejected stream. Record digests exclude metadata and the column header and normalize line endings to LF. The verifier also checks the audit against each original row.

```sh
python docs/literature/array-liftover/verify.py --markers markers.txt.gz --chain hg19ToHg38.over.chain.gz --target hg38.fa --jar omicsmatic.jar --work verify-array
```

To regenerate the reference hashes, add `--python27 /private/bin/python2.7 --crossmap /private/CrossMap.py` using the unmodified script from the pinned wheel and dependencies listed in the results. Use an isolated environment only for this historical test. Remove disposable verification directories after checking the result.
