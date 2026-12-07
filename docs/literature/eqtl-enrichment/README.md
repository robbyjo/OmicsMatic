# Benchmark human annotations against fine-mapped eQTLs

OmicsMatic's `eqtl-enrichment` command measures how often an existing genomic annotation overlaps an eQTL and how often its assigned gene matches the observed eGene. Paper P153 used this benchmark to compare methods across tissues. The published counts recover 13.9% correct-gene recall and 14.9-fold enrichment for scE2G Multiome at the paper's 0.177 cutoff. [Study](https://doi.org/10.1038/s41588-026-02695-8) · [Paper evidence](PAPERS.md)

| Starting material | Command | Output |
| --- | --- | --- |
| Original eQTL, background, partition, TSS and published annotation files | `eqtl-enrichment prepare` | Three BED tracks for evaluation |
| Prepared tracks and a tissue-to-biosample map | `eqtl-enrichment benchmark` | Enrichment, confidence intervals and gene-linking recall by score and distance |
| Published counts and the original multiple-testing family size | `eqtl-enrichment metrics` | Recalculated enrichment, recall, intervals and P values |
| Original study-style configuration and a compatible upstream runtime | `eqtl-enrichment original` | Tables from the authors' Snakemake, R and BEDTools workflow |

The three Java commands run locally. The original command uses the versioned upstream workflow. Both paths have examples, input schemas and dependency recovery instructions. [Native guide](NATIVE.md) · [Original adapter guide](ADAPTER.md) · [Pinned upstream source](https://doi.org/10.5281/zenodo.18320671)

## Validation

- **From intervals.** On chromosomes 19, 21 and 22, Java prepared both immune-cell annotation tracks from raw public inputs. Against the original workflow it matched all 38 generated score thresholds and all 3,450 numerical checks across 460 table rows for scE2G Multiome and inverse distance. Both evaluations used the same public common-variant panel. [Native comparison](NATIVE-COMPARISON.json) · [Inputs and independent count checks](ORIGINAL-SCIENCE.json)
- **From the paper's counts.** Java reproduced 33,813 statistics from 3,757 deposited rows. Independently querying the released K562 annotation reproduced all 50 published eQTL count fields across blood and spleen. The common-variant panel used for the replay is documented separately because changing the panel can change enrichment. [Count-table comparison](STUDY-NATIVE.json) · [K562 results](STUDY-K562.json)
- **Original software.** The adapter was also checked against a separate direct run on chromosome 22 GM12878 annotations and lymphoblastoid eQTLs. The comparison covers ten outputs with 12,720 rows, including missing and infinite statistics. [Adapter comparison](ADAPTER-LCL.json) · [Diagnostics](ADAPTER-DIAGNOSTICS.json) · [Executable and local tests](BUILD.json)

**Missing inputs or software.** Exit 3 identifies the file, runtime or dependency to supply. Exit 2 reports an invalid input or execution error. Read the terminal message and, for the original adapter, the run's `WARNINGS.md`. Correct the named issue and choose a new output directory. [Troubleshooting](ADAPTER.md)
