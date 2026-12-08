# IsoQuant 3.5.0 original caller

`isoquant original` runs the GPL-2.0 IsoQuant executable distributed by the authors. The wrapper checks the exact 3.5.0 banner and retains the caller's scientific output, log and warnings. The reference FASTA is required for annotation-guided and annotation-free modes. [Upstream release](https://github.com/ablab/IsoQuant/tree/8ed062d16e4724aae38a1806cc1ba7d6055b6be7) · [Original software paper](https://doi.org/10.1038/s41587-022-01565-y)

```sh
java -jar omicsmatic-0.4.1.jar isoquant original \
  --reference chr22.fa --annotation chr22.gtf --bam mcf7.bam \
  --data-type nanopore --prefix observed --threads 1 --out results
```

Supply a sorted genomic BAM with its adjacent index, or pass raw FASTA/FASTQ reads through `--fastq` for mapping with minimap2. Omitting `--annotation` requests reference-genome-guided discovery without an annotated transcript set. Use `--no-model-construction true` with an annotation for assignment and quantification alone. `--splice-correction none` explicitly disables the upstream alignment-correction strategy. Passing no strategy lets the original caller select it. The selected sample directory under `original/` contains the unchanged counts, TPMs, assignment tables and discovered models for the chosen mode. `products.tsv` lists the files and sizes. An absent runtime, dependency or BAM index produces exit 3. A caller-rejected annotation or invalid analysis setting produces exit 2. Inspect `WARNINGS.md`, `caller.log` and `version.log` for details.

The installer accepts a clean prefix, the generation-verified release archive, the Python environment receipt and the qualified minimap2 binary. Install Python 3.12 and pip with support for `--python` first. The runtime receipt records the exact package versions and binary hashes. Decompress the restored chromosome FASTA and GTF before running the commands below. [Runtime](ORIGINAL-RUNTIME.json) · [Versioned source and references with restore commands](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/isoquant/original_restore.py \
  --prefix "$HOME/.local/opt/omicsmatic/isoquant/3.5.0" \
  --archive isoquant-3.5.0.tar.gz --runtime-receipt docs/literature/isoquant/ORIGINAL-RUNTIME.json \
  --minimap2 /path/to/minimap2
```

### Measured human long-read check

The SG-NEx MCF7 direct-RNA replicate 3 run 1 provided 8,156 primary reads entirely within GRCh38 chromosome 22, positions 37,000,000 through 44,000,000 in zero-based half-open coordinates. The check preserved the producer's genomic positions, CIGARs and reference bases. The BAM also contains additional alignments for some reads. Raw-read remapping used FASTQ recovered from its mapped primary records, with the original qualities, against the complete chromosome. This regional benchmark establishes agreement with software behavior. It does not estimate transcript discovery accuracy. [SG-NEx public resource](https://registry.opendata.aws/sg-nex-data/) · [Data paper](https://doi.org/10.1038/s41592-025-02623-4)

| Observed profile | Scientific files compared | Original transcript models |
| --- | ---: | ---: |
| Annotated genomic BAM with exon, intron and SQANTI-like output | 14 | 93 |
| Annotation-free genomic BAM | 5 | 47 |
| Assignment and quantification with usable-read TPM normalization | 6 | Model construction disabled |
| FASTQ remapping with splice correction disabled | 11 | 93 |

All 258,019 scientific rows across these outputs agreed. The comparator removed run-specific command paths from headers and decompressed gzip files. It preserved duplicate rows. The upstream exon/intron writer emits overlapping gene IDs directly from a Python set. The comparison therefore checked exact set membership together with coordinates, strand and counts, and recorded raw-text differences. All four profiles yielded the original low-poly(A) warning, which has implications for model selection. The adapter preserves that warning. [Scientific comparisons](ORIGINAL-COMPARISON.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json)

During the `usable_reads` run, a read-only observer copied each original per-chromosome `.stats` file immediately before IsoQuant deleted it. Both `__usable` denominators were 8,844. The final two count files and two TPM files exactly matched the independent uninstrumented run. The final count files retain `__ambiguous`, `__no_feature` and `__not_aligned`; the upstream merge omits `__usable` there. [Observer](../../../tools/literature/isoquant/original_usable.py)

The producer's composite annotation had duplicate transcript identifiers that IsoQuant rejected. That error and its actionable diagnostic were checked independently. The four positive profiles use the original Ensembl GRCh38 release 91 chromosome 22 annotation. Scientific read-level files, all direct and packaged result tables, and the source's duplicate-ID control have a private, fully reread archive. The reference receipt covers the reproducible FASTA, both GTFs and the original software separately. [Input recovery](../../../tools/literature/isoquant/original_inputs.py) · [Run profiles](../../../tools/literature/isoquant/original_profiles.py) · [Private restoration receipt](ORIGINAL-RETENTION.json)
