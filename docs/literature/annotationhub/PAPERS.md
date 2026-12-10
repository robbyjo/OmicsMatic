# P227 transcript annotation and count import

P227 studied misexpression in human whole blood. Its Methods name AnnotationHub 2.18.0, BiocFileCache 1.10.2, BiocGenerics 0.32.0 and tximport 1.14.2 together with Salmon 1.1.0. Across the 250 frozen full texts, P227 was the sole paper naming the three annotation-support packages. The released scripts distinguish their roles. [Paper](https://doi.org/10.1016/j.ajhg.2024.06.017) · [Frozen source audit](STUDY-SOURCE-ROLES.json)

The native guide covers hub queries and transcript mapping. The original runtime and supporting-package guides give the exact cache and method-dispatch checks. [Native annotation commands](NATIVE.md) · [Original AnnotationHub](ORIGINAL.md) · [BiocFileCache](BIOCFILECACHE.md) · [BiocGenerics](BIOCGENERICS.md)

**If an older standalone JAR reports “No suitable driver found for jdbc:sqlite”, use the corrected packaged build listed with the final numerical comparison and rerun into a new output directory.** The failed attempt emitted no transcript map.

## From the Salmon output to three count matrices

The workflow built a 31-mer Salmon index from a file named `Homo_sapiens.GRCh38.cdna.all.fa`. The filename identifies human GRCh38 cDNA; the FASTA release, exact index bytes and build log were unavailable. Salmon quantification used paired-end ISR libraries, sequence, GC and positional bias correction, variational Bayes optimization and 100 bootstraps. The STAR section separately specifies Ensembl 97. The transcript-import module explicitly requests **Ensembl 99**. [Nextflow entry point](https://github.com/wtsi-hgi/nextflow-pipelines/blob/04760d1318da98db22bd5c0717ed61da56d08d1c/pipelines/rna_seq.nf) · [Salmon module](https://github.com/wtsi-hgi/nextflow-pipelines/blob/04760d1318da98db22bd5c0717ed61da56d08d1c/modules/rna_seq/salmon.nf)

The invoked R script calls `query(AnnotationHub(), c("Ensembl 99 EnsDb", "Homo sapiens"))`, selects the first match, then runs `transcripts(edb, return.type="DataFrame")`. A historical Bioconductor 3.10 replay returned one match, AH78783. The study did not save its own cache index or resource checksum. We confirmed the column names in the real ensembldb 2.10.0 DataFrame. Selection `Tx[, c(9,7)]` yields **tx_id_version, gene_id**. The first row is `ENST00000387314.1 → ENSG00000210049`. The example comment in the authors’ file displays an unversioned transcript ID. Keeping the actual version suffix is material to the join. [Active R script](https://github.com/wtsi-hgi/nextflow-pipelines/blob/04760d1318da98db22bd5c0717ed61da56d08d1c/bin/rna_seq/tximport.R)

The three outputs are default gene-level estimated counts, transcript-level estimated counts (`txOut=TRUE`), and gene-level counts with `countsFromAbundance="lengthScaledTPM"`. The point-estimate comparison below includes the corresponding abundance and effective-length matrices for each. Bootstrap resampling was outside this import check.

The source directly calls AnnotationHub and tximport. BiocFileCache supports the hub’s metadata and payload caching. BiocGenerics supplies methods dispatched inside the analysis. The historical constructor exercised two `BiocGenerics::sort` calls. The study authors wrote no separate BiocFileCache or BiocGenerics analysis call in the invoked R script. These are three named packages with distinct responsibilities. [Original generic-dispatch checks](ORIGINAL-GENERICS.json)

## ROPN1B and Figure 5G

The carrier figure follows a separate path. The authors’ Python notebook selects ROPN1B transcript versions from GENCODE v31, reads each carrier's Salmon TPM directly from `quant.sf`, and divides each transcript TPM by the sum across the selected ROPN1B transcripts. This is a within-carrier percentage. The saved output reports ten inversion carriers. The plotting script also reads an expression-positive noncarrier average. The nine versions in its plotted order all occur in both GENCODE v31 and the Ensembl 99 EnsDb. The tenth, canonical ENST00000514116.6, appears in Figure 5F and is omitted from the Figure 5G plotting list. [Carrier notebook](https://github.com/tvdStichele/interval_misexpression_manuscript/blob/dbedae20b640a22c7c394a2bbc16be08505db698/7_mech_dissect/5_other_mechanisms/ropn1b_inversion/misexp_inversion_example.ipynb) · [Plotting script](https://github.com/tvdStichele/interval_misexpression_manuscript/blob/dbedae20b640a22c7c394a2bbc16be08505db698/figs/interval_misexp_fig5_final.Rmd#L258-L328)

We measured the single displayed noncarrier average using the original figure’s colored legend and a 299-pixel interior bar. ENST00000510450.1 occupies approximately 35%, ENST00000505382.5 approximately 21%, and ENST00000504401.1 approximately 19%. Allow about one percentage point for image resolution. The published supplemental workbook contains eight gene, feature and enrichment tables. It provides no exact Figure 5G percentage matrix. The original whole-blood RNA sequencing and whole-genome sequencing are controlled under EGA EGAD00001008015 and EGAD00001008661. Individual carrier expression was not reconstructed. [Aggregate figure measurement and reference coordinates](STUDY-SOURCE.json)

GTEx v8 provides an independent public tissue-level comparison. All ten whole-blood median transcript TPM values for ROPN1B are zero, so normalization by their sum is undefined. Testis has a positive denominator. Nine versioned transcript IDs match GENCODE v31 exactly; GTEx reports ENST00000514116.5 for the remaining transcript. Normalizing these tissue medians answers a different question from averaging within-person percentages among selected expressing noncarriers. [GTEx expression endpoint](https://gtexportal.org/api/v2/expression/medianTranscriptExpression?datasetId=gtex_v8&gencodeId=ENSG00000114547.9&tissueSiteDetailId=Testis)

## Measured public import

We used the three prespecified K562 controls labeled Neg, RFP and GFP from GSE201237. Their original public Salmon files use Ensembl 96 and contain the same 228,297 versioned transcript IDs. These real cell-line libraries check whether the annotation-to-matrix handoff preserves measured counts across releases. [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201237)

| ID handling | Matched transcripts | Unmapped transcripts | Genes in the resulting matrix |
| --- | ---: | ---: | ---: |
| Authors’ literal Ensembl 99 versioned map | 220,626 | 7,671 | 62,612 |
| Separate stable-ID sensitivity | 227,137 | 1,160 | 63,776 |

The separate native stable-ID export selects the EnsDb field `tx_id`. Its entire table is checked against R and against stripping the suffix from the versioned native output. The original R stable-ID sensitivity uses its own unversioned map with `ignoreTxVersion=TRUE`. Combining that unversioned map with the untouched versioned quantifications and the default exact matching raised tximport’s genuine zero-overlap error. This is an intentional diagnostic. The authors’ literal versioned map succeeds. The control libraries have zero estimated counts for the ten ROPN1B transcripts. They support whole-transcriptome import validation; the nonzero testis comparison comes from the public GTEx aggregate source. The figure, controls and proportions do not identify carrier status in these other samples.

The corrected JAR (`81378b82c60a4f5d200a41e77aa098b4c85ae259d99b4b5b3748ad420f88e59a`) matched the historical R transcript-to-gene map byte for byte. We checked 3,181,689 matrix cells in the three original modes and 1,147,968 more in the two stable-ID sensitivities. All feature sets and sample columns matched. Across the 4,329,657 abundance, count and effective-length values, the maximum absolute difference was 5.31 × 10⁻¹⁰ and the maximum absolute difference scaled by `max(1, |R value|)` was 1.28 × 10⁻¹⁴. The reported unmapped transcripts and handling of inferential replicates remain visible in the import warnings. [Final comparison](STUDY-QUALIFICATION.json)

## Reproduce the comparison

Restore the ZIP and the separate GENCODE v31 GTF at the exact generations in the reference manifest. Extract the ZIP into `references/`. The three GEO quantification members are byte-identical to the named GEO supplementary downloads. Restore the separately pinned AH78783 SQLite file and historical R packages documented with the original runtime. The database has SHA-256 `8d727e6996e37637d0b534e15f89ad77638aba665efe0202406e03682ca7e996`. [Public sources, immutable generations and restore commands](STUDY-REFERENCES.json)

```bash
set -euo pipefail
: "${SCRIPTS:?tools/literature/annotationhub}" "${ENSDB:?AH78783 SQLite}" "${JAR:?qualified package}"
: "${RSCRIPT:?historical Rscript}" "${R_LIBS_USER:?historical package library}"
export R_LIBS_USER OPENBLAS_NUM_THREADS=1
"$RSCRIPT" --vanilla "$SCRIPTS/study_direct.R" "$ENSDB" references direct
bash "$SCRIPTS/study_package.sh" "$JAR" "$ENSDB" references direct packaged
python3 -B "$SCRIPTS/study_verify.py" --refs references --ensdb "$ENSDB" --direct direct --package packaged --jar "$JAR" --out comparison.json
mkdir source
python3 -B "$SCRIPTS/study_source.py" --sources source --references references --ensdb "$ENSDB" --out source.json
```

The source audit downloads only pinned public Git blobs and uses Pillow to measure the printed noncarrier average. The comparison checks each observed matrix row and sample, recomputes the per-gene sums independently from Salmon NumReads and audits which values were omitted. Each result directory must be fresh.

## Storage after validation

Removing the temporary builds, package libraries, caches and comparison outputs freed 14,733,164,544 bytes (13.72 GiB) across the five measured cleanup operations. The public study inputs and pinned database can be restored from the exact GCS generations in the [reference manifest](STUDY-REFERENCES.json).

[Packaged build](CLEANUP-BUILD.json) · [Cache and S4 validation](CLEANUP-CACHE.json) · [Native validation](CLEANUP-NATIVE.json) · [Study comparison](STUDY-CLEANUP.json) · [Historical R environment](CLEANUP-ORIGINAL.json)
