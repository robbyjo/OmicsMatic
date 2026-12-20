# Summarize GTDB taxonomy and GTDB-Tk reports

`gtdbtk summarize` reads existing assignments entirely in Java. It needs no installed GTDB-Tk or reference database. See [Original GTDB-Tk workflows](ORIGINAL.md) for new classifications and trees.

```sh
java -jar omicsmatic.jar gtdbtk summarize --taxonomy taxonomy.tsv.gz --out taxonomy-results
java -jar omicsmatic.jar gtdbtk summarize --summary classification.tsv --out report-results
```

## Input

Choose one UTF-8 tab-separated file, plain or gzip-compressed with a `.gz` suffix. Give each genome a unique nonblank ID. Choose a new output directory for each run.

**`--taxonomy`** takes two columns without a header, genome ID followed by classification. The seven semicolon-separated ranks must appear in order, as in `d__Domain;p__Phylum;c__Class;o__Order;f__Family;g__;s__`. Leave the prefix in place for each unnamed rank.

**`--summary`** takes a classification report with the following case-sensitive column names. Order is flexible. The reader preserves extra named columns.

```text
user_genome	classification	classification_method	closest_genome_reference	closest_genome_reference_radius	closest_genome_taxonomy	closest_genome_ani	closest_genome_af	closest_placement_reference	closest_placement_radius	closest_placement_taxonomy	closest_placement_ani	closest_placement_af	placement_taxonomy	note	other_related_references(genome_id,species_name,radius,ANI,AF)	msa_percent	translation_table	red_value	warnings
```

The name containing commas is one field. Older headers may substitute `fastani_` for `closest_genome_`, `pplacer_taxonomy` for `placement_taxonomy`, and `aa_percent` for `msa_percent`. Only `closest_placement_radius` may be absent. Its output cells then stay empty.

## Results and diagnostics

- `classifications.tsv` preserves the original classification, status, deepest named rank and seven rank labels. Empty and `N/A` classifications are missing. `Unclassified`, `Unclassified Bacteria` and `Unclassified Archaea` remain separate from missing values and from seven unnamed ranks.
- `ranks.tsv` separates distinct labels from distinct lineage paths. A label under two parents contributes two paths. `lineages.tsv` counts genomes per named path. Estimating abundance requires a separate measurement.
- `counts.tsv` tallies status, deepest rank and available methods. Report inputs also produce `evidence.tsv`, preserving measurement text, placements, notes and source warnings.

Check `analysis-status.json` and any `WARNINGS.md`. **Exit 3** means the file is missing or contains no assignment rows. Restore a populated file. **Exit 2** means the command or data failed validation. Check duplicate IDs, overlapping aliases, row widths and rank order before retrying.
