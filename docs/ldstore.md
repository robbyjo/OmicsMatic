# LDstore regional correlation matrices

The [R010 study workflow](gwas-reference.md) starts from BGEN genotypes. Use the [panel and LD guide](qctool.md) for that operation. This page describes exporting a matrix previously written in BCOR format.

Use `ldstore-tools` to export signed correlations from an existing LDstore 2.0 BCOR v1.1 file for human GWAS fine-mapping. The Java command runs on Windows or Linux without installing LDstore.

```text
java -jar omicsmatic-0.4.1.jar ldstore-tools --bcor region.bcor --out region-export
java -jar omicsmatic-0.4.1.jar ldstore-tools --bcor region.bcor --rsids ordered-ids.txt --out subset-export
```

`matrix.ld` contains the space-separated square matrix of signed correlations. Both axes follow `variants.tsv`, which gives the variant identifier, chromosome, coordinate, both alleles and the stored Z-file row index. Full exports preserve file order. For a subset, provide one exact, unambiguous ID per line in the desired order. The extractor reads all four BCOR v1.1 precision levels and records sample count, precision, selected dimensions and input hashes in `manifest.yaml`. Text export takes quadratic time and output space in the number of selected variants. Use a regional subset when appropriate.

**Warnings and required actions**

- Keep both axes in the same order as the fine-mapping summary statistics and align their alleles. Confirm the reference cohort and per-trait sample membership separately. The BCOR header reports only the sample count.
- Missing off-diagonal correlations appear as `NaN`. Read `WARNINGS.md` and check those variant pairs against the originating genotypes before fitting a fine-mapping model.
- Exit 2 means an input, selection or output error. Read the diagnostic, correct the named issue and rerun to a new directory. Existing output directories are protected.
- **BCOR generation remains pending.** For a signed text matrix directly from diploid BGEN dosages, use [ldstore-tools from-bgen](qctool.md). Workflows requiring a binary BCOR still need an existing file from the right cohort or an authorized producer. Neither command performs fine-mapping.

The AGES protein GWAS provides independent LDstore2-generated matrices and matching Z files for two validated loci, covering 285 and 1,107 variants in 5,656 participants. All 1,306,674 full-matrix cells and 32 selected-submatrix cells matched independent decoding. Variant IDs, positions, chromosomes and both alleles matched the study Z files. The published files use one-byte precision. Synthetic tests also exercise two-, four- and eight-byte precision and missing correlations. [AGES dataset by Alexander Gudjonsson, CC BY 4.0](https://zenodo.org/records/5711426) · [BCOR field specification](http://www.christianbenner.com/bcor_v1.1.html) · [Pinned GCS copies and restore commands](literature/ldstore/REFERENCE-GCS.json) · [Qualification](literature/ldstore/QUALIFICATION.json)

The three papers in the original LDstore source review used LDstore to calculate in-sample dosage LD. The quantitative-traits study published the script that writes BDOSE and BCOR and supplies BCOR to FINEMAP. The peptic-ulcer and obesity papers describe the LD calculation and sample selection but leave their intermediate file formats unspecified. [Paper-specific roles](literature/ldstore/SOURCE-ROLES.json) · [Quantitative-traits study script](https://zenodo.org/records/10934238/files/finemap.sh?download=1)
