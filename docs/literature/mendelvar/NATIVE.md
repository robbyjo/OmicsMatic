# MendelVar overlap and keyword review

Use `mendelvar overlap` to find Mendelian disease evidence for genes within human GWAS intervals. Supply the annotation rights, assembly and exact database release applicable to the analysis. For an existing MendelVar disease-overlap table, `mendelvar review` selects evidence by explicit terms and columns. These commands cover the positional and text-review steps. The separate `original-overlap` command runs the upstream positional calculation. [Original overlap program](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/user_input/find_gene_overlaps.py) · [MendelVar paper](https://doi.org/10.1093/bioinformatics/btaa1096)

## Input tables

Both commands read UTF-8 tab-separated text and support gzip-compressed inputs. Use positive one-based inclusive coordinates. Chromosomes may be written as `1`–`22`, `X`, `Y` or with a `chr` prefix. Single-base loci have equal start and end coordinates.

| Input | Columns |
| --- | --- |
| Loci | `genome_build`, `ID`, `chrom`, `interval_start`, `interval_end` |
| Prejoined gene and disease annotations | `genome_build`, `annotation_version`, `chrom`, `gene_start`, `gene_end`, `strand`, `gene_name`, `alias_symbol`, `hgnc_id`, `Ensembl_gene_id`, followed by one or more disease-evidence columns |
| Keyword list | One literal search term per line, without a header |
| Review input | Original `disease_overlap.txt` or the native output described below |

Use one annotation row per gene–disease evidence record. Rows for the same HGNC gene must agree on its canonical transcript bounds, strand, symbol and Ensembl ID. The original workflow uses APPRIS canonical transcripts where available and otherwise the longest transcript. A caller preparing the native input selects those definitions when joining gene data to disease evidence. Blank aliases become `NA`. The overlap calculation excludes source rows with HGNC ID `NA`. The source uses GENCODE v19 for GRCh37 and v31 for GRCh38. Record the annotation release, transcript release and input checksums used for each comparison. [Source assembly and canonical-transcript processing](https://github.com/MRCIEU/mendelvar_standalone/tree/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/genome)

## Run the commands

```sh
java -jar omicsmatic.jar mendelvar overlap --intervals loci.tsv --annotations gene-disease.tsv \
  --genome-build GRCh38 --annotation-version 2025-05-01 --gene-upstream 0 --gene-downstream 0 --out overlap

java -jar omicsmatic.jar mendelvar review --input overlap/disease_overlap.txt \
  --genome-build GRCh38 --annotation-version 2025-05-01 \
  --fields disease_name,hpo,do,disease_description --keywords terms.txt \
  --hpo-obo hp.obo --do-obo doid.obo --out review
```

Locus and annotation assembly declarations must agree. The per-row annotation release must match the command. For a previously published table with no embedded build or release, use the assembly and snapshot documented by its provider. Source and keyword input hashes are recorded for each run.

The optional 5′ and 3′ gene flanks are measured on the transcribed strand and range from zero to 20,000 bp. The calculation clips at genomic position 1 and counts touching endpoints as overlapping. It writes the original unextended gene bounds. Rows in `disease_overlap.txt` are ordered by chromosome, locus start and end, then gene start and end. The first 11 columns follow the upstream schema. Additional columns retain the caller’s disease evidence in order. Repeated input loci and disease-evidence rows retain their multiplicity. [Pinned upstream implementation](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/user_input/find_gene_overlaps.py)

The review matches any listed term as a literal, case-insensitive substring in any selected field. Each selected input record is emitted once in `selected.tsv` with the original columns and order. The accompanying `keyword-matches.tsv` identifies the one-based source record, locus, gene, field and term for every match. Repeated source rows remain separate. A field containing ontology identifiers supports literal identifier queries. To search the names and definitions of those IDs, include the corresponding fields in `--fields` and supply `--hpo-obo`, `--do-obo` or both. Each OBO must declare its own `data-version`. The command records that release and the file SHA-256. Multiple input IDs may be separated by semicolons, commas or vertical bars. Bare numbers retain their leading zeros and are qualified with the field's namespace (`HP` or `DOID`). An exact primary class takes precedence, even when obsolete. A unique, explicitly declared alternate ID resolves to its primary class when the input has no primary stanza. An alternate with competing targets is reported as unresolved. Ontology search uses the term's name and definition. It keeps obsolete terms marked and uses each record's direct annotations.

`ontology-matches.tsv` records the field, original ID, canonical ID, primary/alternate status, obsolescence, property, matching keyword, complete property text and ontology release. `ontology-unmapped.tsv` lists each unresolved source-record, field and ID. Inspect those rows and verify the source release and namespace before drawing conclusions. Selected rows preserve all original identifiers and descriptions. The public study’s aggregate results identify human reviewers’ gene selections. Matching a supplied term gives a traceable text hit. [P120 thyroid GWAS Methods](https://doi.org/10.1038/s41588-025-02410-z)

**Warnings and errors.** Missing input returns exit code 3. Restore that input before rerunning. Conflicting assemblies or releases, malformed bounds, contradictory canonical gene definitions and a complete absence of positional disease overlap return exit code 2. Check the input and use a new output directory. A valid keyword review with zero matches produces header-only results and a warning to check the fields and vocabulary. Runs with diagnostics write `WARNINGS.md` and `analysis-status.json`.

## Public qualification data

The University of Bristol published a GRCh38 worked example based on the Yap baldness GWAS. Its download includes the input index variants, run settings and complete disease-overlap table. The verifier uses the publicly reported gene bounds and their evidence from one index locus per gene to check the positional calculation at the original loci. It independently compares keyword selections to every record of the authors’ table. The original reference stores HPO and Disease Ontology IDs. The verifier repeats the paper’s three published words (`thyroid`, `immune`, `immuno`) with and without caller-provided, versioned public ontologies, comparing all output rows and every explanation. The larger MendelVar annotation database remains a caller prerequisite for discovery beyond the released genes. [Bristol worked example](https://mendelvar.mrcieu.ac.uk/static/inrich_sample_yap2018.zip) · [Reproducible native verifier](../../../tools/literature/mendelvar/validate_native.py)


The Bristol input contains **617 distinct nonempty index-variant records**. The archived output assigns 3,187 disease-evidence rows to 507 loci and 858 genes. Rebuilding gene intervals from the published evidence and applying the documented ±500 kb query width yielded 3,139 rows at 500 loci and 845 genes. Every one of those rows agreed with an exhaustive coordinate calculation. The packaged Java and genuine original MendelVar/GIGGLE runs agreed on all 20 columns in the same row order. Against the archived example, 3,131 evidence rows were shared, 56 appeared only in the archive and eight appeared only in the replay. The 56 archived rows span 22 gene–locus pairs with printed gaps of 277 to 9,899 bp. The eight replay-only rows span six pairs in two chromosome-7 intervals clipped at position 1. [Per-pair coordinate and full-table validation](NATIVE-VALIDATION.json)

| Reviewed input | Disease-evidence rows | Literal matches, rows / loci / genes | Matches including ontology text, rows / loci / genes |
| --- | ---: | ---: | ---: |
| Complete published Bristol Yap table | 3,187 | 177 / 111 / 91 | 378 / 199 / 207 |
| P120 lead intervals with the projected Bristol annotation | 981 | 74 / 37 / 48 | 133 / 60 / 92 |

The HPO and DO fields in the Bristol table contain numeric identifiers. Adding ontology names and definitions selected another 201 Bristol rows and 59 P120 rows. Independent checks matched all 1,162 Bristol ontology property explanations and all 495 P120 explanations, including original IDs and the exact text matched. Every queried ontology ID resolved. The P120 analysis covers 350 lead intervals and the 360 genes with disease evidence recovered from the projected annotation. The authors’ historical ontology snapshots were unspecified. This comparison used the dated 22 October 2025 HPO and 31 October 2025 Disease Ontology releases. [HPO release](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2025-10-22) · [Disease Ontology release](https://github.com/DiseaseOntology/HumanDiseaseOntology/releases/tag/v2025-10-31) · [Complete aggregate checks and input hashes](NATIVE-VALIDATION.json) The private study archive retains the selected source keys and their unique explanations. [Private restoration record](NATIVE-STUDY-ARCHIVE.json)
