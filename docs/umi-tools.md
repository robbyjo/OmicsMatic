# UMI-tools

Use `umi-tools --method dedup` for coordinate-based BAM deduplication, `count` for molecule counts from a gene-tagged BAM, and `collapse` for grouping a pool of counted barcodes. The T-cell study used UMI-tools 1.0.1, then quantified genes with featureCounts. The lineage study used UMI-tools to group barcodes differing at fewer than four positions across cell lines and time points. It gives neither a software release nor the network rule. [T-cell study](https://doi.org/10.1038/s41586-024-08314-y) · [Lineage study](https://doi.org/10.1038/s41588-026-02714-8) · [Source review](literature/umi-tools/SOURCE-ROLES.json)

### Pooled lineage barcodes in Java

```sh
java -jar omicsmatic.jar umi-tools --method collapse --engine native --network cluster \
  --distance 3 --counts pooled-barcodes.tsv --out lineage-clusters
```

Supply a tab-separated file with columns `barcode` and `count`. Each row gives a distinct, equal-length sequence in uppercase A/C/G/T/N and its positive read count. This operation groups the supplied barcodes as one pool. The native connected-component algorithm links sequences within the requested Hamming distance. Endpoints in a transitive chain can differ by more than that distance. Each row of `groups.tsv` records the barcode, its input count, the selected representative, the total group count and the number of highest-count barcodes. For ties, Java selects the lexicographically smallest top barcode. The original implementation can order tied representatives differently.

To run the original networks, select `--engine upstream --python /path/to/environment/bin/python` and explicitly choose `--network cluster`, `adjacency` or `directional`. Using distance 3 reproduces the reported mismatch criterion. Record the network choice when recreating the lineage analysis. GEO sample GSM8285571's 36,601 features are gene-expression features, and its cell barcode file identifies droplets. Recreating the paper's cell assignments requires the pooled lineage-barcode counts and the cell-to-lineage observations. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8285571) · [UMI-tools network definitions](https://umi-tools.readthedocs.io/en/latest/the_methods.html)

### Original UMI-tools 1.0.1 on Linux

Where local installation is permitted, restore the tested private environment from the explicit Linux x86-64 package list. Set `--python` to the interpreter in that environment. Native barcode grouping runs on a Java installation alone. [Environment lock](literature/umi-tools/linux-64.lock)

```sh
micromamba create -y -p "$HOME/.local/opt/omicsmatic/umi-tools/1.0.1" \
  --file docs/literature/umi-tools/linux-64.lock
py="$HOME/.local/opt/omicsmatic/umi-tools/1.0.1/bin/python"

java -jar omicsmatic.jar umi-tools --method dedup --python "$py" \
  --bam coordinate-sorted.bam --umi-source tag --umi-tag RX \
  --network directional --distance 1 --seed 123456789 --out dedup

java -jar omicsmatic.jar umi-tools --method count --python "$py" \
  --bam gene-annotated.bam --umi-source umis --gene-tag XF --out gene-umi-counts
```

Supply a coordinate-sorted BAM with an index. Choose `--umi-source read_id` for a read-name suffix (the default separator is underscore), `tag` for a SAM UMI tag, or `umis` for the original tagged-read-name convention. Set `--paired true` for paired processing. Gene counting accepts `--per-cell true`, gene assignment tags, and the upstream tag exclusion regex. Keep the BAM, its index and the UMI encoding together. Upstream logs and `summary.json` accompany the resulting `deduplicated.bam` or `counts.tsv`. [Original release](https://github.com/CGATOxford/UMI-tools/tree/289b9cc87f35bd06249ef6ae680e590524bc83f3)

### Warnings and required actions

- **Missing or incompatible runtime.** Exit 3 records the skipped analysis in `WARNINGS.md`. Restore the locked environment on an allowed Linux host and pass its interpreter to a new run.
- **Missing UMI tags, invalid barcode input or missing BAM index.** Inspect the named tags and input encoding, correct the file or options and rerun. Exit 2 withholds the result. Partial outputs and the process log remain under `partial/` for diagnosis.
- **Incomplete pairs.** Inspect the first- and second-mate counts, original log and `WARNINGS.md`. The public paired fixture returned 114 first mates and 43 second mates under the original defaults. To discard specific record classes, use `--unpaired-reads discard`, `--chimeric-pairs discard` or `--unmapped-reads discard` with `--paired true`. In the paired fixture, discarding all three classes still produced 157 alignment records, but the retained records changed.
- **Grouping ambiguity.** A different network can produce substantially different results on the same counts. For 535 observed five-base UMIs from the authors' human chromosome 19 fixture, distance one gave one connected component, 123 directional groups and 234 adjacency groups. This pooled comparison tests the network definitions. BAM deduplication groups reads in their mapping context. [Validation results](literature/umi-tools/QUALIFICATION.json)

### Reproduce the validation

Restore the archive from its recorded GCS generation, verify its SHA-256, and extract it to an empty directory. Run the following command from the source checkout with Java 21 on the path. It compares complete BAM record streams, both author-provided count tables, and barcode memberships against the original UMI-tools package. [Reference sources and recovery checksums](literature/umi-tools/REFERENCE-GCS.json)

```sh
PYTHONHASHSEED=0 "$py" -s tools/literature/qualify_umi_tools.py \
  --jar /path/to/omicsmatic.jar --reference /path/to/extracted-reference --out /path/to/new-comparison
```
