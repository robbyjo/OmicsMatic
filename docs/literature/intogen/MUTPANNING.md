# MutPanning input preparation and gene filtering

[Paper P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) names MutPanning among seven components of IntOGen v2023. The paper does not identify the exact component build. The [workflow](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/intogen.nf) consumes the standard filtered table. The two commands below implement its input formatters and the last two filtering stages in Java.

**External work required.** Run the significance model, query generation and BLAT separately. No reference genome, alignment, software license or cancer census is provided. Use authorized, version-matched files. A successful upstream exit alone cannot confirm BLAT ran. The [driver](https://github.com/vanallenlab/MutPanningV2/blob/b0bb2430aa0ddd1f346259973249c6e89dc7564d/MutPanning.java#L201-L226) selects Linux or macOS binaries. Verify the alignment log, query file and PSLX output before proceeding. These checks use synthetic controls and do not reproduce the paper.

## Prepare the cohort

Run with a new output directory each time. Use one cohort per parsed IntOGen VEP file. Name the file after the cohort before the first dot. Remove underscores from cohort names before preparation. They delimit the model in the query name. Gene IDs with underscores are unsupported by the original query parser.

```sh
java -jar omicsmatic-0.4.1.jar intogen mutpanning-prepare \
  --vep TEST.parsed.tsv --chain hg38ToHg19.over.chain.gz --out prepared
```

Supply a tab-delimited header with `#Uploaded_variation`, `Location`, `STRAND`, `SYMBOL` and `Consequence`. Use `id__sample__REF__ALT__position`, an unprefixed chromosome in `Location` such as `1:101`, strand 1 or -1, uppercase A/C/G/T/N and a dash for the empty allele. The identifier supplies the one-based position. The chain maps hg38 to hg19, with UCSC chr prefixes. Verify the assemblies independently. Chain validation cannot prove their identity.

* [Mutations](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/core/intogen_core/formatters/mutpanning_muts.py) go to `mutations.maf` in input order. The command projects the start base only. SNP, DNP, TNP and deletions end at the lifted position plus reference length minus one. Insertions add one. Unsupported substitutions and starts lacking one unique hit are counted and omitted.
* **Review reverse and cross-chromosome mappings.** The source keeps the original chromosome, strand and alleles. The command warns about those cases. Inspect or exclude them before using the table. Avoid using this format as a general coordinate conversion.
* [Samples](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/core/intogen_core/formatters/mutpanning_samples.py) go to `samples.tsv`, including samples with only omitted variants. Java assigns contiguous zero-based IDs in first appearance order. The upstream Python set has no guaranteed order. Join by sample name.

## Filter raw significance

Keep all records from the same cohort, reference release and model. Supply the original `ApprovedSymbols.txt`, `BlackList.txt` and `census.csv` in the filter directory. Supply the **raw** gene table with Name, TargetSize, TargetSizeSyn, Count, CountSyn, SignificanceSyn, FDRSyn, Significance and FDR. Use the original two-line FASTA queries and DNA PSLX, including the header separator and both sequence fields.

```sh
java -jar omicsmatic-0.4.1.jar intogen mutpanning-filter \
  --raw SignificanceRaw/SignificanceTEST.txt --filter-dir Hg19/SignificanceFilter \
  --query PostSignFilter/Query.fa --pslx PostSignFilter/OutputBLAT.txt \
  --cohort TEST --out filtered
```

[Step 2](https://github.com/vanallenlab/MutPanningV2/blob/b0bb2430aa0ddd1f346259973249c6e89dc7564d/Filter_Step2.java) emits headerless `masked.tsv` in query order. It considers only single-block alternate alignments with at least 25 contiguous matching bases spanning the hotspot. Reverse alignments use reverse complements. Each aligned query block must agree with the FASTA sequence. Regenerate PSLX if the sequence check fails. For the separate uniform analysis, add `--uniform true` and use `SignificanceUniformTEST.txt`. If the selected group has no usable alignment evidence, inspect the upstream run and use a verified mask where appropriate.

An alternative for an existing completed run is to replace all query, PSLX, cohort and uniform options with `--masked PostSignFilter/MaskedPositions/MaskedPositionsTEST.txt`. Verify its provenance yourself. The original mask has four headerless tab-separated fields, gene, chromosome, position and alternate index. Gene-only rows are accepted. An explicitly empty mask triggers a warning. Never fabricate an empty file to bypass a missing step.

[Step 3](https://github.com/vanallenlab/MutPanningV2/blob/b0bb2430aa0ddd1f346259973249c6e89dc7564d/Filter_Step3.java) maps previous symbols and aliases, flags synonymous FDR below 0.25, masked genes and blacklist hits, then restores census entries. With duplicate normalized names only the first matching raw row receives the positional mask. Review the original-order `filter-audit.tsv` for removals, duplicates and rescues. The seven columns in `mutpanning.tsv` retain the input significance and FDR. Rows sort by ascending FDR and descending count with input order breaking ties. Pass a nonempty standard-model table to [intogen fit](FIT.md) using `--mutpanning` with matching companion tables.

## Resolve warnings before use

Inspect stderr, `WARNINGS.md` when present, `analysis-status.json` and `manifest.yaml` for input hashes, counts and output status. **SKIP3** means a named input or alignment evidence is missing. Supply the indicated files. **FAIL2** covers malformed tables, invalid chains, contradictory options and inconsistent alignments. Correct the data and rerun in a fresh directory. Neither failure publishes a partial gene table.

## Reproduce the controls

[Recorded checks](MUTPANNING.json) cover generated VEP and chain records, two model branches, supplied-mask reuse, census rescue, missing evidence and invalid input. The [verifier](../../../tools/literature/intogen/verify_mutpanning.py) runs offline by default. With `--upstream` it downloads SHA-256 pinned public sources and a pyliftover 0.4.1 wheel into the new work directory and runs them there. No package installation is needed. Use a JDK with java and javac on PATH and Python 3. The upstream run also compares masks and filtered calls on 180 additional forward and reverse queries spanning the 25-base threshold. Compare all six main tables after line-ending normalization and compare samples by membership with contiguous IDs. Remove the generated check directory after review.

```sh
python tools/literature/intogen/verify_mutpanning.py --jar build/cli/omicsmatic-0.4.1.jar --work check-mutpanning --upstream
```
