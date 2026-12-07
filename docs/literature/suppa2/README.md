# SUPPA2 alternative splicing

OmicsMatic generates splice-event definitions from a GTF, assembles a transcript TPM matrix from Salmon files, and estimates event and isoform inclusion in Java. Original SUPPA 2.3 and 2.4 adapters also support differential splicing and clustering. Each original analysis records its source fingerprint. [Native expression commands](NATIVE.md) · [Native event definitions](EVENTS.md) · [Original commands and installation](ORIGINAL.md)

| Command | Result |
| --- | --- |
| `suppa2 salmon-matrix` | Sample-level transcript TPMs aligned by identifier across Salmon files |
| `suppa2 generate-events` | Splice events or isoforms with their inclusion and denominator transcripts |
| `suppa2 psi` | Percent spliced in, reported as a fraction, and optional total TPM for each event |
| `suppa2 isoform-psi` | Each transcript's fraction of its locus's expression |
| `suppa2 original-events`, `original-psi`, `original-isoform` | Corresponding analyses with an original Python release |
| `suppa2 original-diff`, `original-cluster` | Differential splicing and clustering with the selected upstream release |

**Choose the transcript annotation before interpreting PSI.** P201 used Ensembl release 110 and Salmon transcript TPMs to estimate inclusion in Indonesian whole blood. The authors tested population differences with separate fractional regression. The participant files require controlled access. Their public code and annotation support a reconstruction of DNM3 exon 17, including its single inclusion transcript and four denominator transcripts. [Study audit](PAPERS.md) · [Published article](https://doi.org/10.1016/j.ajhg.2024.09.004)

In six public GEUVADIS RNA-seq libraries, Java preserved all 1,202,406 input TPMs and reproduced the original PSI and missingness in 359,616 comparisons across five profiles. An independent Ensembl chromosome 19 check matched all 80,828 original event or isoform rows and 202,751 visualization exons across five annotation profiles. Separate tests cover the denominator calculation for disconnected transcript loci. [Measured expression](NATIVE-COMPARISON.json) · [Event definitions](NATIVE-EVENTS.json) · [Split-locus check](ISOFORM-SPLIT.json)

On the full study annotation, both workflows reproduced 297,986 original strict event definitions and their transcript memberships. The paper reports 38,144 observed events shared among populations. The observed events depend on participant expression, and the published figures give different estimates from their bar heights. The annotation alone cannot establish which participant events passed expression filters. [Study audit](PAPERS.md)

In a second public dataset, the original workflow and deposited results agreed on all 89,532 finite differential inclusion estimates and 73,941 missing calls for the 163,473 common event IDs. The deposit contains 15,635 additional IDs. Empirical P values differed with the set of available events used for the null distribution. [Upstream comparison](ORIGINAL.md)

**Read the warning file for every skipped or failed analysis.** A missing transcript makes its event PSI `NA` in every sample. Zero denominator expression or a failed expression threshold produces `nan` in the affected sample. Missing inputs or an unavailable requested runtime produce exit code **3**. Invalid input or failed upstream execution produces exit code **2**. A classical differential analysis on the verified 2.3 source failed inside upstream code. The adapter reports that failure and keeps its diagnostic output. [Original diagnostics](ORIGINAL-DIAGNOSTICS.json) · [Native event diagnostics](EVENTS-DIAGNOSTICS.json)
