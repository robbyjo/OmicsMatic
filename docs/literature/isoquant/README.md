# IsoQuant long-read quantification

Use `original` for the IsoQuant 3.5.0 workflow. The two Java commands work directly with upstream model mappings and gene, transcript or model counts. [Original release](https://github.com/ablab/IsoQuant/tree/8ed062d16e4724aae38a1806cc1ba7d6055b6be7) · [IsoQuant methods paper](https://doi.org/10.1038/s41587-022-01565-y)

## Run IsoQuant

```sh
omicsmatic isoquant original --reference genome.fa --bam sample.bam \
  --annotation genes.gtf --data-type nanopore --out sample-run
```

Install version 3.5.0 and supply its executable through `--isoquant FILE` if needed. The genomic BAM should be coordinate-sorted with its index alongside it. Use `--fastq` for unaligned reads when minimap2 is available. The original products appear in the sample directory listed in `products.tsv`. Check `WARNINGS.md` and `caller.log` if IsoQuant reports low poly(A) or zero assignments. Each run requires a fresh output directory. Missing dependencies produce exit 3. Invalid data or unsuccessful execution produces exit 2. [Runtime guide](ORIGINAL.md)

## Allocate reads to transcript models

```sh
omicsmatic isoquant model-counts --mapping sample.transcript_model_reads.tsv.gz \
  --check-counts sample.transcript_model_counts.tsv --out allocation
```

Each uniquely assigned read contributes one count. The default `unique_only` strategy retains observed zero-count models. With `--strategy with_ambiguous`, a read associated with three model entries contributes one third to each entry. Repeated entries contribute separately. Every `*` row records one unassigned observation for the usable-read denominator. Outputs are `counts.tsv`, `counts.tsv.stats` and `tpm.tsv`. Unmapped reads absent from the mapping are outside the reported statistics.

Keep the original mapping order. IsoQuant prints each construction block's assigned entries followed by any unassigned entries. A flat export can lose the information needed to allocate a reused read ID when neighboring blocks have no unassigned entries. The optional third column `scope` identifies the original construction block for each row. With `--check-counts`, Java checks every feature count and the original ambiguous and no-feature totals when present. A discrepancy produces exit 2. Supply the original block IDs or use the upstream count table if independent allocations cannot be recovered. [Original model allocation](https://github.com/ablab/IsoQuant/blob/8ed062d16e4724aae38a1806cc1ba7d6055b6be7/src/graph_based_model_construction.py) · [Mapping format](https://github.com/ablab/IsoQuant/blob/8ed062d16e4724aae38a1806cc1ba7d6055b6be7/src/transcript_printer.py)

## Normalize feature counts

```sh
omicsmatic isoquant tpm --counts sample.gene_counts.tsv --out gene-tpm
omicsmatic isoquant tpm --counts allocation/counts.tsv --normalization-method usable_reads \
  --stats allocation/counts.tsv.stats --out model-tpm
```

Both Java commands default to `simple`. They calculate TPM from the recorded decimal counts using the column sum as denominator. Ungrouped `usable_reads` uses the original usable-read total and reports residual mass as `__unassigned`. Supply a statistics file containing `__usable` or the known total through `--usable-reads N`. The final merged upstream count table omits that statistic. Grouped matrices always use independent column sums. For a single group literally named `count`, set `--grouped true`. Input can be plain TSV or gzip. [Source normalization](https://github.com/ablab/IsoQuant/blob/8ed062d16e4724aae38a1806cc1ba7d6055b6be7/src/long_read_counter.py) · [Count-file merger](https://github.com/ablab/IsoQuant/blob/8ed062d16e4724aae38a1806cc1ba7d6055b6be7/src/file_utils.py)

## Validation on measured RNA

Across nine SG-NEx human MCF7 count tables, all 17,723 feature rows produced byte-identical TPM files to direct IsoQuant 3.5.0. This covered annotation-guided, annotation-free, raw-read remapping and assignment-only runs. Three model mappings also reproduced the original feature counts and the published ambiguous and unassigned totals. The two assignment-only tables used the original internal denominator of 8,844 reads, captured before IsoQuant removed its intermediate statistics. Overlapping genes, transcripts and profiles recur in these tests, so the row total is a count of comparisons. [Human results](NATIVE-COMPARISON.json) · [Packaged tests](BUILD.json) · [Private result recovery](NATIVE-RETENTION.json)

The independent benchmark recovered 10 of 26 withheld physical spike-in isoforms on Nanopore R10.4 and eight on R9.4. With the full annotation, both runs recovered 66 of 69. A separate comparison of two wild-type worm technical replicates reproduced the original gene, transcript and model TPMs. [Spike-in benchmark](REVIEW.md) · [Paper audit and external host controls](PAPERS.md)
