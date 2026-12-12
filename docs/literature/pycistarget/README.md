# pycisTarget for sets of accessible chromatin regions

The human developmental reproductive tract atlas used pycisTarget to test transcription-factor motif enrichment in tissue-specific topic regions and differentially accessible regions (DARs). The Methods describe the union of these regions. In the released notebooks the authors preserve each topic and each DAR set as a named group, and run the analysis separately for epithelium and mesenchyme. [Article](https://doi.org/10.1038/s41586-025-09875-2) · [Verified study calls](NOTEBOOK-CALLS.json)

## Map measured regions to the database

Use a headered tab-separated input with `collection`, `set`, `chrom`, `start` and `end` columns. The database input is a BED file containing the unique coordinates of its region columns. Both inputs use the same genome build, chromosome names and zero-based, half-open coordinates. Plain text and gzip are supported.

~~~sh
java -jar omicsmatic.jar pycistarget map --regions atlas-topics.tsv.gz \
  --database screen-regions.bed.gz --fraction 0.4 --out mapped-topics
~~~

For each positive interval overlap, Java divides the shared length by each interval’s length. A pair passes if either fraction strictly exceeds the supplied threshold. For example, a four-base intersection between two ten-base intervals falls exactly on 0.4 and is excluded. A two-base database interval fully inside a ten-base target passes because the database fraction is 1.0. Touching boundaries contribute zero bases. [Original pycisTarget interval-mapping documentation](https://pycistarget.readthedocs.io/en/stable/pycistarget_chip-RTD.html)

`products/mappings.tsv` reports both coordinates, shared bases and both fractions. `unmapped.tsv` preserves each input row without a qualifying match. `sets.tsv` reports how many input rows mapped and how many pairs resulted for each collection and set. The same coordinate may belong to several sets. When an entire set has zero matches, the native mapper reports that result and warns that the tested original helper can raise an error on the empty result.

On a reconstruction from one 20-postconception-week donor, Java matched every coordinate pair and every missing input row returned or implied by the original helper. The epithelial analysis had 59,510 membership rows in 18 topics, with 76,491 mapping pairs and 1,997 unmapped rows. The mesenchymal analysis had 76,876 membership rows in 24 topics, with 101,792 mapping pairs and 2,471 unmapped rows. Both used the same 1,837,304 database intervals. [Mapping validation](MAP-VALIDATION.json) · [Archive verification](MAP-ARCHIVE.json)

## Motif enrichment in one reconstructed donor

Each tissue supplied its own Topic1 region set. The table gives the number of enriched motif clusters among the 5,876 tested. Topic numbers belong to separate tissue models. [Human study inputs](PAPERS.md) · [Original comparisons](ORIGINAL-VALIDATION.json) · [Native comparisons](DEM-VALIDATION.json)

| Region set | Epithelial cisTarget | Epithelial DEM | Mesenchymal cisTarget | Mesenchymal DEM |
| --- | ---: | ---: | ---: | ---: |
| All regions | 111 | 20 | 116 | 0 |
| Promoters excluded | 65 | 4 | 99 | 0 |

Native Java agreed with original DEM on every selected motif and foreground hit. A second comparison against SciPy covered all 23,504 motif statistics rows, including the two zero-result cases. The original cisTarget and DEM adapters agreed with separate calls to the original package on enrichment, annotations, mappings, motif hits and cistromes in all eight runs. [Native scores and tolerances](DEM.md) · [Original runtime and controls](ORIGINAL.md)

**Study limits.** The authors’ original cross-donor topic models, DAR sets and motif results were unavailable. This comparison used one donor and an Ensembl release 113 reconstruction for the transcript starts. In the promoter-excluded branch the original software retained 31,354 epithelial and 41,197 mesenchymal background database regions. Record the effective memberships when interpreting or reproducing these results. [Study inputs and promoter settings](PAPERS.md)

## Run a prepared contrast

`pycistarget study` reads a tissue’s topic membership table (`topic`, `feature`) and optional DAR table (`group`, `feature`) and produces the named region table for `map`. The feature field uses `chr:start-end`. For an original run, use its region table, the matching Feather database and the motif annotation release.

~~~sh
java -jar omicsmatic.jar pycistarget study --topics region-members.tsv --out tissue
java -jar omicsmatic.jar pycistarget original --method dem \
  --sets tissue/map-inputs.tsv --collection Topics --target Topic1 \
  --database hg38_screen_v10_clust.regions_vs_motifs.scores.feather \
  --annotations motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --tss protein-coding-tss.tsv --python /path/to/authorized/python --out topic1-original
~~~

Use `--method cistarget` with the rankings Feather for rank-based enrichment. Supply matching transcription start sites when applying promoter controls and record how they were obtained. The native DEM operation accepts a score matrix with `region_id` followed by motif columns and a membership table with `contrast`, `group` and `region_id`. It returns statistics for the supplied motif family, including motifs that do not pass selection. Mapping can place a database region in both groups even when the original query sets are distinct. Java retains membership in both distributions and reports the count for each contrast in the manifest.

~~~sh
java -jar omicsmatic.jar pycistarget dem --scores motif-scores.tsv.gz \
  --regions effective-contrasts.tsv.gz --log2fc-thr 0.5 --motif-hit-thr 3 --out native-dem
~~~

## Original software and study settings

The notebooks use the human hg38 SCREEN v10 clustered motif rankings for cisTarget and motif scores for DEM. They request analyses with all regions and after removing promoters within 500 bp. The cisTarget parameters are an AUC fraction of 0.005, a normalized enrichment score threshold of 3 and rank fraction of 0.05. DEM uses a log2 fold-change threshold of 0.5, motif-hit threshold of 3 and maximum background size of 500. Both notebooks select direct and orthology motif annotations. [Epithelial and mesenchymal notebook arguments](NOTEBOOK-CALLS.json)

The original analyses require a privately supplied academic pycisTarget installation on the execution host. The validated runtime is version 1.0a2, the dependency used by the project’s previously approved SCENIC+ stack. The atlas notebooks do not pin a package version. Keep the installation and source-bearing captures in the authorized environment. [Runtime provenance](RUNTIME-PROVENANCE.json) · [Upstream terms](https://github.com/aertslab/pycistarget/blob/8cd78f110f4eeeb38d8f7006a1100a13d636d984/LICENSE.txt)

**If a run is skipped (exit 3)**, read the diagnostic, restore the named input or supply your authorized runtime, and retry in a new output directory. **If a run fails (exit 2)**, inspect the recorded error, correct the named input or method settings, and retry. Before interpreting empty results, review unmapped regions, effective foreground/background membership, genome build and motif annotation release.
