# Native SUPPA2 event definitions

Generate annotated splice events from exon features in a one-based, inclusive GTF. SUPPA2 2.3 and 2.4 share the same event generation, GTF grouping and variable-boundary implementations. The paper's script names release 2.3. [SUPPA 2.3 source](https://github.com/comprna/SUPPA/tree/24a095cd339bbb708f6ea255afe4b902a6a79712) · [P201](https://doi.org/10.1016/j.ajhg.2024.09.004)

~~~sh
java -jar omicsmatic.jar suppa2 generate-events \
  --gtf genes.gtf.gz --format ioe --events SE,SS,MX,RI,FL \
  --boundary strict --out splice-events

java -jar omicsmatic.jar suppa2 generate-events \
  --gtf genes.gtf.gz --format ioi --out isoform-definitions
~~~

The IOE contains one event ID, the transcripts supporting its inclusion form, and all transcripts contributing to either form. The associated GTF contains the original browser display intervals and alternative-form labels. Group SS generates A3 and A5. Group FL generates AF and AL. The assignment reverses with transcript strand. The release's MX comparison uses the sum of its two flanking coordinates. Native output preserves this rule, including matched sums with different endpoints. Total transcript memberships are written in deterministic name order. Upstream writes this field from a Python set. Use the event and transcript IDs when joining outputs. [Original definitions](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/lib/event.py)

`--boundary variable` changes splice-site and retained-intron definitions and can share transcripts between nearby events. `--threshold` defaults to 10 bases. A value of zero keeps separate variable-boundary events. Each original event ID remains in the output after memberships are shared. GTF display exons use a default edge length of 100 bases. Set `--exon-length` to change the track rendering. [Variable-boundary definitions](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/lib/var_event.py)

`--pool-genes true` splits disconnected transcript groups of the same gene first, then merges overlapping genes on the same chromosome and strand. The ordinary IOI preserves a gene's transcript group as supplied unless pooling is requested. For `suppa2 isoform-psi --gtf`, the original program always splits disconnected transcript groups and sums within each in genomic span order. A supplied IOI controls the grouping for `--ioi`. [Gene model](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/lib/gtf_store.py) · [Original isoform PSI](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/psiPerGene.py)

## Human chromosome 19 comparison

All 85,471 chromosome 19 exon records were extracted from the human Ensembl GRCh38 release 110 annotation. The subset covers 14,418 transcripts in 3,076 chromosome/strand/gene groups. Five complete original and packaged analyses used strict boundaries, variable boundaries at 10 bases, pooled strict boundaries, and IOI with and without pooling. All seven event classes were exercised on both strands. [Versioned human reference and restore command](EVENTS-REFERENCE.json)

| Profile | Event or isoform rows |
| --- | ---: |
| Strict event definitions | 15,590 |
| Variable event definitions | 20,435 |
| Pooled strict event definitions | 15,967 |
| Isoform definitions | 14,418 |
| Pooled isoform definitions | 14,418 |

All 80,828 event and isoform rows matched the original release in event IDs and transcript membership, including the order of every positive transcript list. All 202,751 visualization exon records matched with multiplicity, interval coordinates and alternative-form identifiers. A separate control checked original isoform PSI on interleaved chromosomes, reused gene IDs, antisense overlap and disconnected loci. The authors’ genome-wide primary-assembly comparison and population results are documented separately. [Event comparisons](NATIVE-EVENTS.json) · [Split-locus PSI](ISOFORM-SPLIT.json) · [Study evidence](PAPERS.md)

## Warnings and recovery

A valid annotation with no qualifying event produces a header-only table and an explicit warning. A missing GTF returns exit code 3. Malformed exon coordinates, unsupported options and an existing output destination return exit code 2. Read the diagnostic on stderr and in the new run's `WARNINGS.txt`. Check the input GTF, transcript identifiers and event options, then choose a fresh output directory. [Diagnostic cases](EVENTS-DIAGNOSTICS.json) · [Retained scientific outputs](EVENTS-RETENTION.json)
