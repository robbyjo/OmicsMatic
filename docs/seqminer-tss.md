# Mouse transcription-start coordinates from seqMINER

The Nature study joined differentially expressed mouse gene IDs to the historical UCSC refGene mm9 transcription-start list that Ye et al. distributed with seqMINER. OmicsMatic implements this coordinate lookup in Java. The authors used deepTools for subsequent enrichment profiles. The separate Nature Genetics study used Seqminer2, an R genotype reader, for the MetaSTAAR benchmark. Its indexed VCF hard-call workflow has a separate [Seqminer2 command guide](seqminer2.md). [Mouse study](https://doi.org/10.1038/s41586-024-08333-9) · [seqMINER](https://doi.org/10.1093/nar/gkq1287) · [Genotype study](https://doi.org/10.1038/s41588-025-02403-y) · [Seqminer2](https://doi.org/10.1093/bioinformatics/btaa628)

## Run the lookup

Download the original uncompressed reference or restore its verified GCS generation. Supply one case-sensitive gene symbol per line in a headerless text file. For exact RefSeq accessions, use `--id-type transcript`. Gzip is supported for identifier lists with a `.gz` extension. [Original reference download](https://sourceforge.net/projects/seqminer/files/Reference%20coordinate/refGene_mm9_TSS.bed/download) · [Generation-pinned restore commands and checksums](literature/seqminer-studies/REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/seqminer/mm9-refgene-75028390/refGene_mm9_TSS.bed#1796378041878508' refGene_mm9_TSS.bed
java -jar omicsmatic-0.4.1.jar seqminer-tss --ids genes.txt --reference refGene_mm9_TSS.bed --out mm9-tss
```

The command writes standard BED6 with the query ID as the name, a score of zero and the original strand. All 30,392 source coordinates have equal start and end. Each query retains every matching entry in source order, including exact duplicates. Repeated queries produce repeated output. `mapping.tsv` includes the input row, original gene symbol, RefSeq accession and coordinates. `unmatched.tsv` identifies excluded input rows. The manifest records counts and checksums.

## Warnings and required actions

- **Review unmatched IDs before using the BED.** Check identifier type, spelling, case and annotation release. A valid lookup may return an empty BED. Ensembl IDs require a separately justified, versioned crosswalk before use with this reference.
- **Keep coordinates in mm9.** Before using the BED in another program, check its handling of zero-width features. Any interval expansion or assembly conversion needs to be recorded separately.
- **Exit 3** means the reference is unavailable. Restore it and rerun. **Exit 2** means the command failed. Read stderr, check the reference checksum, supply one ID per line and choose a new output directory.

## Validation and study coverage

| Input | Query rows | Matched | Unmatched | BED rows |
| --- | ---: | ---: | ---: | ---: |
| GSE171127 RNA-seq gene symbols | 23,309 | 22,444 | 865 | 29,278 |
| GSE98124 HTSeq identifiers, using the gene-symbol key | 40,914 | 0 | 40,914 | 0 |
| All distinct RefSeq accessions in the historical file | 29,585 | 29,585 | 0 | 30,392 |
| Repeated, case-mismatched and unknown IDs | 4 | 2 | 2 | 28 |

An independent R join reproduced every line of the BED, mapping and unmatched tables for all four inputs. A malformed query failed without publishing partial results. The two GEO tables qualify lookup behavior on source datasets named by the authors. The final 72-hour differential gene sets were unavailable for this comparison. The paper reports approximately 4–5% unmatched per differential set. [Validation record](literature/seqminer-studies/QUALIFICATION.json) · [Independent comparison](../tools/literature/seqminer_tss/qualify.R) · [Study roles](literature/seqminer-studies/SOURCE-ROLES.json)
