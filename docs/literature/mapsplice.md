# MapSplice partner annotation for existing human junctions

**Use `mapsplice audit` first if the report already has partner names.** It compares those names with genes that span the two breakpoints on the specified strands. Use `mapsplice annotate` when the final five annotation fields are absent. Neither command uses supplied names to choose a gene.

**Scope and skipped analysis.** [R006, supplementary methods, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7) lists MapSplice 2.2.1 among seven fusion callers. It appears in 35 of the 49 [displayed groups](fusion-reports.md). This independent Java implementation starts with existing human fusion junction evidence. Read alignment, junction discovery, original caller execution and replication of the study are outside its scope. For those steps obtain the appropriate upstream software and permissions separately. The Java commands require no MapSplice installation.

## Start with one human sample

Match the assembly, chromosome names and annotation release to the caller inputs. The examples below use the public files in [sources.json](mapsplice/sources.json). For the second command create `junctions.tsv` by copying the first 57 tab-separated fields of every line of `annotated.txt` and discarding all later fields. Give each command a fresh output directory.

```sh
java -jar omicsmatic-0.4.1.jar mapsplice audit --input annotated.txt --gtf gencode.v26.annotation.gtf.gz --add-chr --out audit
java -jar omicsmatic-0.4.1.jar mapsplice annotate --input junctions.tsv --gtf gencode.v26.annotation.gtf.gz --add-chr --gene-types protein_coding,IG_C_gene --prefer-exon --out reconstructed
```

* Use UTF-8 plain text or gzip. The headerless input starts with a chromosome pair separated by `~`, two positive one-based coordinates, an ID, a nonnegative support count and two strand signs. The remaining evidence fields through 57 pass through unchanged. Keep the exact column order and empty fields. No support threshold is applied.
* Audit requires 62 fields. Fields 58–62 contain `from_fusion`, `fusion`, the same two strands separated by a comma, and the two comma-delimited gene lists. Each list can end in a comma. Both modes accept one trailing tab. Do not supply other MapSplice output partitions.
* Use a nine-column GTF with gene features. Gene and exon records require consistent quoted `gene_id` and `gene_name`, strand and contig. Match both endpoints to inclusive gene spans. A gene may span an intron at a breakpoint. `--add-chr` prefixes the query for GTF matching only. It rejects already prefixed names. No lift-over or symbol alias conversion occurs.
* Start without filters. `--gene-types` restricts eligibility to the listed types on gene features. `--prefer-exon` then narrows a tie to exonic genes if any remain at that position. A single intronic candidate is still eligible. A tie between two exonic genes stays ambiguous. Use a complete GTF with exon features before interpreting this choice.

## Inspect results before comparing callers

Read **WARNINGS.md** and **analysis-status.json** first. The command reports diagnostics on standard error. Supply the required readable files after **SKIP3** (exit 3) or skip the analysis. After **FAIL2** (exit 2), correct the input layout, annotation, options or destination and rerun in a new directory. Argument or output errors can occur before a directory is created. **NO_RESULT** (exit 0) means no rows qualified. Check chromosome naming, annotation, filters and exclusions. It provides no evidence of biological absence.

| File | What to check |
| --- | --- |
| `endpoints.tsv` | Each row has sides A and B. EXACT means a unique gene with the supplied name. INCLUDED means every supplied name is present among multiple genes. PARTIAL means some names match. DIFFERENT means none match. UNCHECKED identifies input without reported names. |
| `candidates.tsv` | All overlapping gene IDs, types and symbols. Exon membership, genomic exon start and genomic exon end are independent flags. Eligible reflects type selection and selected reflects the final set after any tie handling. |
| `decisions.tsv` | MISSING takes precedence over AMBIGUOUS. SAME_GENE excludes pairs sharing an ID or symbol. Only KEEP rows have an output row number. |
| `fusions_well_annotated.txt` | Each side has one distinct partner. Output uses GTF symbols even when they disagree with the supplied ones. Original evidence stays in order, followed by five annotation fields, a trailing tab and LF. |
| `summary.tsv` and `manifest.yaml` | Event, endpoint and reference counts, settings and checksums. An endpoint may occur in more than one event. |

To compare the reconstruction with the accompanying STAR-Fusion report, save the following tab-separated lines as `reports.tsv` alongside the example files.

```text
caller	file
MapSplice	reconstructed/fusions_well_annotated.txt
STAR-Fusion	companion.tsv
```

```sh
java -jar omicsmatic-0.4.1.jar fusion-reports combine --input reports.tsv --out comparison
```

This partial comparison ranks 63 rows. It retains 56 votes for 44 distinct unordered gene pairs, 12 of which appear in both reports. The original and reconstructed inputs give identical rank, evidence and consensus files. Two callers cannot establish three-caller agreement.

## What changes with the reference

The [EnFusion example](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/test_data/test/mapsplice/fusions_well_annotated.txt) contains 26 previously called rows, 52 ends and 50 distinct stranded positions. This example is independent of the R006 participants. The exact MapSplice GTF for the example is unknown. These GRCh38 releases are comparators. Of 65 distinct versioned gene IDs in the companion STAR-Fusion file, 58 match v26, 65 match v29 and 11 match v45. This comparison cannot identify the MapSplice release.

| GENCODE human | Selection | Unique exact ends | Ambiguous ends | Different ends | Output rows |
| --- | --- | ---: | ---: | ---: | ---: |
| v26 | All spans | 49 | 3 | 0 | 23 |
| v29 | All spans | 48 | 3 | 1 | 23 |
| v45 | All spans | 45 | 6 | 1 | 21 |
| v26 | Two types only | 50 | 2 | 0 | 24 |
| v26 | Exon preference only | 51 | 0 | 1 | 26 |
| v26 | Two types and exon preference | 52 | 0 | 0 | 26 |

**The two filters were chosen after inspecting this example.** The last row is a reconstruction check. Its agreement cannot establish accuracy on new samples. At row 9, exon preference alone changes `KIAA0586` to `HSBP1P1`. Restricting to `protein_coding,IG_C_gene` removes that alternative. At rows 19 and 20 exon preference selects `ROS1` over `RP1-179P9.3`. In v29 and v45, row 22 yields `CCDC32` at the position reported as `C15orf57`. Both labels remain visible in the audit.

## Repeat offline

Download the five public files using the URLs and local names in [sources.json](mapsplice/sources.json) into `inputs`. Keep the GTF files compressed. From the `docs/literature` directory with the JAR and inputs available there, run the [independent Python verifier](mapsplice/verify.py) with Python 3.11 or later, Java and the executable JAR.

```sh
python mapsplice/verify.py --java java --jar omicsmatic-0.4.1.jar --inputs inputs --out check.json
```

The verifier checks lengths and SHA-256 hashes, then independently scans the GTFs and compares candidate sets, per-end labels, row decisions, totals and output bytes. The seventh run removes the five annotation fields before applying both v26 filters. It reconstructs the original 26 rows byte for byte. Missing dependencies cause SKIP3. Mismatches or a pre-existing results file cause FAIL2. Restore the pinned inputs, check the Java diagnostics and choose a new result file before retrying.
