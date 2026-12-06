# Inspect an AmpliconArchitect reconstruction

Use the two original text files from one amplicon to inspect directed junctions, copy estimates and ordered walks. A graph file or a cycles file can also be supplied on its own. Plain text and gzip inputs are supported.

```sh
java -jar omicsmatic.jar ampliconarchitect inspect \
  --graph sample_amplicon1_graph.txt \
  --cycles sample_amplicon1_cycles.txt --out inspection
```

| Table in the output directory | Contents |
| --- | --- |
| `sequence-edges.tsv` | Each input sequence edge in file order, with direction, copy count, coverage, source size, mapped reads and inclusive length. |
| `breakpoint-edges.tsv` | Each source, concordant or discordant adjacency, including the historical `breakpoint` label. Both endpoints and directions, original copy count, supporting pairs, homology length and sequence are retained. |
| `intervals.tsv`, `segments.tsv` | Original identifiers, chromosome, inclusive endpoints and inclusive length. A segment in a decomposition can span multiple graph edges. |
| `walks.tsv`, `walk-steps.tsv` | Input cycle identifiers, copy counts and every signed segment occurrence. The step table records traversal entry and exit coordinates. |
| `summary.tsv` | Graph or cycle totals for the supplied files and the source-defined amplified size and copy-count calculations. |

### Reading the coordinates and summaries

AA records a sequence interval with a minus strand at its low base and a plus strand at its high base. For example, a segment from 10 to 12 spans three bases. An adjacency joins two oriented positions. A source endpoint has position −1. The two directions in the file are preserved, including a repeated vertex in a self-junction. A positive homology size gives the reported homology length and a negative size indicates an insertion. Missing sequence fields and the literal source value `None` remain distinguishable. The computed `orientation_class` follows the v1.6.r2 `breakpoint_edge.type()` method, which calls a junction across chromosomes `discordant`. [Upstream graph implementation](https://github.com/AmpliconSuite/AmpliconArchitect/blob/c3350be450bd24bbd34891428be1dce1c78a059b/src/breakpoint_graph.py)

In a walk, `0` represents a connection to sequence outside the reconstruction or an undetermined position. Its direction and position in the walk are retained. It adds zero bases. A reverse step enters at the high base, and traversing the same genomic segment twice counts its bases twice. A walk containing a source step is labeled `open`. A `closed` walk describes the fitted graph topology. P011 used a separate classifier and cohort criteria to assign its ecDNA and other amplification classes. [AA file guide](https://github.com/AmpliconSuite/AmpliconArchitect/tree/c3350be450bd24bbd34891428be1dce1c78a059b) · [AmpliconClassifier](https://github.com/AmpliconSuite/AmpliconClassifier)

The original AA summary includes edges whose estimated copy count is at least 2.5. For each qualifying sequence edge let `w = high − low`. `AmplifiedIntervalSize` sums `w`. `AverageAmplifiedCopyCount` divides the sum of `copy_count × w` by the sum of `w + 1`, with the original default of 2 when no edges qualify. Original interval and walk lengths use inclusive endpoints. The native `breakpoint_edges` field counts all input adjacency records, including source and concordant records. The original summary has a separate count for discordant breakpoint calls. [Upstream summary writer](https://github.com/AmpliconSuite/AmpliconArchitect/blob/c3350be450bd24bbd34891428be1dce1c78a059b/src/bam_to_breakpoint.py)

### Count junction endpoints in a repeat annotation

```sh
java -jar omicsmatic.jar ampliconarchitect junction-overlap \
  --graph sample_amplicon1_graph.txt --repeats hg38_TA_AT.bed.gz --out repeat-overlap
```

Supply positive-width BED intervals in the same assembly and chromosome naming scheme as the graph. Prepare the BED for the repeat motifs of interest. The command takes each endpoint at the original numeric AA position `p` and tests the one-base BED interval `[p, p+1)`. A repeat ending at `p` therefore contributes zero, and a repeat starting at `p` contributes one. The endpoint test follows the first/last-base convention of the original FASTA fetch. This explicit convention supports a reproducible overlap analysis. P011 reported its repeat source and BEDTools software, while the precise historical endpoint window and cohort whitelist remain unavailable. [AA reference interval implementation](https://github.com/AmpliconSuite/AmpliconArchitect/blob/c3350be450bd24bbd34891428be1dce1c78a059b/src/ref_util.py)

`junction-overlaps.tsv` retains each genomic discordant junction in file order, both endpoint hit counts, and indicators for either endpoint and both endpoints. Overlapping and duplicate BED records each increment the endpoint hit count. A junction contributes at most one to the corresponding summary indicator. Source and concordant records are excluded from the denominator. A count of zero is valid for an amplicon with no genomic discordant junctions.

The upstream graph loader returns no edge object for a junction whose endpoint is absent from its vertex dictionary. This occurs for synthetic source vertices in the published GBM39 files. Native inspection preserves each such text record. Validation checks those directed endpoints independently with the original vertex/edge classes and the serialized graph. [Upstream reader](https://github.com/AmpliconSuite/AmpliconArchitect/blob/c3350be450bd24bbd34891428be1dce1c78a059b/src/breakpoint_graph.py)
