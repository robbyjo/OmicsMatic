# Query human DoRothEA regulatory interactions

`dorothea annotate` selects signed regulator–target records from TSV exports of the human DoRothEA R data objects. It can list the targets of a query transcription factor, find regulators of a query target, or export all records that meet a confidence threshold. It runs locally in Java. [Human-global resource](https://saezlab.github.io/dorothea/reference/dorothea_hs.html) · [Human pan-cancer resource](https://saezlab.github.io/dorothea/reference/dorothea_hs_pancancer.html)

```sh
java -jar omicsmatic-0.4.1.jar dorothea annotate --collection human-pancancer --regulons human-pancancer.tsv.gz --genes genes.tsv --min-confidence D --out cancer-targets
java -jar omicsmatic-0.4.1.jar dorothea annotate --collection human-global --regulons human-global.tsv --min-confidence E --out all-global-edges
```

The query is an optional TSV with a `gene` header, one exact symbol per row. A match can occur at either end of a directed edge. Omitting `--genes` exports all confidence-selected records. Both forms accept a plain or gzip-compressed table, with gzip selected by the `.gz` suffix.

## Selecting the reference

| Collection argument | R object | Expression evidence used when constructing the resource | Rows in the verified export |
| --- | --- | --- | ---: |
| `human-global` | `dorothea_hs` | Includes normal tissue expression from GTEx | 454,504 |
| `human-pancancer` | `dorothea_hs_pancancer` | Includes tumor expression from TCGA | 213,230 |

The row counts describe the actual objects exported from Bioconductor 3.19, package 1.16.0. Their contents match the 1.26.0 exports in Bioconductor 3.24. Each canonical export contains one signed row per directed TF–target pair. Supply the collection explicitly. The manifest includes the supplied file hash plus a hash of the four parsed source columns in original row order. A verified export supplied with the other collection label fails with an explanatory message. An alternative release or a reordered report is accepted as a user-declared collection and identified as such in the manifest. [Bioconductor package](https://bioconductor.org/packages/release/data/experiment/html/dorothea.html)

To create a compatible tab-separated export from an installed R package, load the corresponding data object and keep the original order of the rows. The package and version are explicit in the reference record. For example:

```r
data("dorothea_hs_pancancer", package = "dorothea")
columns <- c("tf", "confidence", "target", "mor")
write.table(dorothea_hs_pancancer[, columns], "human-pancancer.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
```

## Confidence, direction and identifiers

The default `--min-confidence D` retains A, B, C and D. A selects only the strongest grade. E selects all five grades. D is the documented default of the historical oncoEnrichR Galaxy wrapper. P169 does not establish an exact run-time cutoff independently. The two original R objects have literal single confidence grades. A compound value such as `A;B` is outside this input schema. The command fails with instructions to check the source export. [DoRothEA vignette](https://saezlab.github.io/dorothea/articles/dorothea.html) · [P169 historical wrapper](../omnipath/P169.md)

DoRothEA’s `tf` is the regulator and `target` is the regulated gene. Mode of regulation (`mor`) is positive one or negative one. Both canonical source tables have complete signed modes. The reader accepts numeric representations of these values and preserves the supplied text. Missing, zero or fractional modes fail validation, including rows outside the requested subset.

Exact symbol matching preserves case and source identifiers. Query duplicates collapse to one query-summary entry in first-seen order. Repeated source records are retained. A directed pair appearing at several grades or with conflicting signs keeps every record. The manifest separately counts repeated annotations with the same TF, target, grade and numeric sign, distinct directed pairs, and pairs supported by both signs.

## Results and interpretation

| File | Contents |
| --- | --- |
| `annotations.tsv` | The original four columns, in source-row order, and `query_overlap`. Values are `TF`, `TARGET`, or `BOTH` for an endpoint query, and `ALL` for a full export. |
| `confidence-counts.tsv` | For each confidence grade, counts of positive and negative source rows, rows passing the cutoff, and rows reported after the optional query. |
| `query-summary.tsv` | Per-symbol source and retained counts separately as TF and target, distinct regulated targets and upstream regulators, and match status. Written when a query is supplied. A self-loop contributes to both endpoint columns and appears once in the edge table. |
| `manifest.yaml`, `analysis-status.json`, `WARNINGS.md` | Input identity, settings, counts, status and any actions needed. |

`ABSENT` means that the exact symbol appears nowhere in the input reference. `BELOW_CONFIDENCE` means it occurs there but passes no selected grade. Review symbol aliases, the human reference and the chosen threshold before interpreting empty results. Missing inputs produce exit 3. Malformed data, an incompatible known reference label or an existing output destination produce exit 2. Correct the indicated input and use a fresh output directory.

P169 annotated genes prioritized at colorectal-cancer GWAS loci using previously established interactions. Its published figures use the oncoEnrichR report, which combines source metadata, graph limits and historical symbol resolution. Its archived global network has missing direction, while the raw R global table here has explicit signs. Use `omnipath tf-target` and its matching historical export for that report. An observed edge or its confidence grade describes prior regulatory evidence. It supplies no sample-level measurement of TF activity. [P169 historical inputs and original R comparison](../omnipath/P169.md) · [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/)

The public study query changes as confidence and tissue context change. The independent comparison reports both edge directions and query coverage at each cutoff. [P169 confidence and sign sensitivity](CONFIDENCE-SENSITIVITY.md)

The packaged full imports matched all 667,734 original rows in source order, including all four source fields and the five grade-specific sign counts for each collection. [Full import comparison](FULL-IMPORT.json)
