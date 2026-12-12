# P008 human developmental atlas motif enrichment

Lorenzi and colleagues tested transcription-factor motif enrichment in accessible chromatin from developing human Müllerian epithelia and mesenchyme. Each tissue notebook builds two named collections from binarized topic regions and cell-type differentially accessible regions (DARs), then supplies them to cisTarget and DEM through the SCENIC+ wrapper. Both methods use human hg38 SCREEN v10 clustered motifs. A ranked region distribution supports cisTarget recovery; DEM compares motif scores in foreground and background regions. Topic fitting precedes this step. The inferred downstream regulatory network has a separate catalog entry. [Paper](https://doi.org/10.1038/s41586-025-09875-2) · [Author notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/analyses_for_figures/figures_3_4_M%C3%BCllerian_Wolffian_regionalisation/TF_inference_scenicplus) · [Topic fitting and binarization](../pycistopic/STUDY-METHODS.md)

## Data available for comparison

The scATAC accession lists 39 library archives plus the IDF and SDRF metadata. The author repository supplies cell-type annotations and analysis code. Supplementary Tables 1–10 describe samples, quality control, probes, marker and spatially variable genes, cell communication and drug annotations. The four figure-source workbooks cover expression results, tissue comparisons and exposure experiments. The archive inventory, source workbooks and released analysis notebooks provide no cross-donor `binarized_topic_region.pkl`, `DARs.pkl` or `menr.pkl` for these two runs. Both notebooks have cleared cell outputs. **Recover the matching historical memberships, original promoter annotation and original enrichment tables from the authors to compare historical motif calls.** [Public scATAC deposit](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15479) · [Publisher supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893920/#Sec55) · [Study code and annotations](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187)

The reproducible study example uses one public human donor, HD_F_GON12877983 at 20 post-conception weeks. The Otsu memberships come from independently checked refits of the original pycisTopic workflow on that donor. Topic numbers identify components within each tissue fit. Topic1 was designated in each tissue before examining motif scores. Cross-tissue Topic1 labels do not establish biological correspondence. [Donor peak preparation](../pycistopic/P008-PEAK-PREPARATION.md) · [Original study model analysis](../pycistopic/ORIGINAL-FITTING.json)

| Donor measurement | Epithelium | Mesenchyme |
| --- | ---: | ---: |
| Study nuclei selected | 181 | 668 |
| Fitted topics | 18 | 24 |
| Topic–region memberships | 59,510 | 76,876 |
| Distinct source intervals | 44,995 | 53,381 |
| Source intervals with no eligible SCREEN overlap | 1,721 | 2,088 |
| Topic–interval–database matches | 76,491 | 101,792 |
| Topic1 source intervals | 4,402 | 3,542 |
| Distinct Topic1 SCREEN regions | 5,377 | 4,749 |
| Source-matched background query intervals | 500 | 500 |
| Mapped background SCREEN regions | 613 | 668 |

The independent overlap calculation uses positive overlap and requires the overlap to exceed 40% of either interval. A genomic interval can recur across topics, and more than one database interval can match a query. The promoter-balanced background uses the original helper with seed 555, a 500-query maximum and a dated Ensembl release 113 reconstruction. It uses the unshifted transcript TSS for protein-coding transcripts after the authors’ chromosome filter. That reference yields 89,819 transcript records and 78,897 distinct TSS. The historical BioMart release was unspecified. [Ensembl 113 gene model](https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz) · [Original workflow settings](NOTEBOOK-CALLS.json)

The authors also request enrichment after excluding promoter-overlapping inputs. In the qualified package, this branch keeps the entire eligible background in the absence of promoter balancing. The original 500-region setting is ineffective for that branch. These are the actual selected denominators after exclusion.

| Promoter-excluded Topic1 contrast | Epithelium | Mesenchyme |
| --- | ---: | ---: |
| Foreground query regions | 3,391 | 2,100 |
| Background query regions | 26,194 | 33,447 |
| Foreground database regions | 3,946 | 2,683 |
| Background database regions | 31,354 | 41,197 |
| Database regions shared between groups after mapping | 1 | 4 |

The effective foreground and background can contain the same database region after different query intervals map to it. Preserve both memberships to reproduce the original score comparison. Across all four tissue and promoter combinations, 532,259,832 projected scores from the original Feather round-tripped to their source binary32 values. Each contrast retains all 5,876 motifs.

The official score and ranking Feathers contain the same 1,837,304 hg38 intervals and 5,876 motif clusters. The score comparison retains every motif for each effective foreground and background region. The ranking comparison reads the unmodified global ranks for the union of both Topic1 sets. Its private partial cache materializes 10,003 distinct region columns and the motif index. Both the full reference region count and each selected region’s values come from the published database. [Official reference files and publisher checksums](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/screen/mc_v10_clust/region_based/) · [Reference verification](STUDY-REFERENCES.json)

## Run the study intake

Run once per tissue. The topic input is the tab-separated `topic, feature, score` membership output from the original pycisTopic model comparison; only the first two named fields determine membership. For DARs, export the group name and each region index as tab-separated `group` and `feature` columns. Use genomic coordinates such as `chr2:102227551-102228051`. The command preserves topic names and applies the author notebooks’ punctuation replacement to DAR group names. Conflicting normalized group names or repeated intervals within a set produce an actionable error. An omitted DAR input produces a topic-only result and warning.

```sh
java -jar "$jar" pycistarget study --topics region-members.tsv --out tissue-input
java -jar "$jar" pycistarget study --topics region-members.tsv --dars dar-members.tsv --out both-collections
java -jar "$jar" pycistarget map --regions tissue-input/map-inputs.tsv --database database-regions.bed --out mapped
```

`map-inputs.tsv` supplies collection, set, chromosome, start and end. `sets.tsv` supplies the original group names and counts. The study tables use a single coordinate build. The reference comparison retains unmapped regions in the denominator. Source accession checks, membership hashes and packaged comparisons are recorded in [STUDY-VALIDATION.json](STUDY-VALIDATION.json).

## Reuse the bounded global-rank reference

**Check each requested set before opening the partial ranking file.** Obtain the verified range archive from the project’s reference custodian. Restore it to a new private directory. Export the effective database region IDs for the requested set, one ID per line. The check verifies the coverage manifest and refuses any missing region. For a different study interval set, acquire its source ranges from the official database or use the full official ranking file. Incomplete cache intervals have sparse-file holes and cannot supply scientific values.

```sh
python tools/literature/pycistarget/study_rank_cache.py restore --archive "$rank_archive" --directory new-rank-cache
python tools/literature/pycistarget/study_rank_cache.py check --directory new-rank-cache --requested requested-db-regions.txt
```
