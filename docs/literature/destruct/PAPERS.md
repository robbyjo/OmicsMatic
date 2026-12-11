# P011 · DeStruct and sample-specific breakpoints in COLO320DM

The authors used DeStruct to call structural variants jointly across four populations of the human COLO320DM cell line. Mondrian ran the single-cell whole-genome workflow in Isabl, with BWA-MEM for alignment. The paper does not specify a DeStruct version. The public release contains joint breakpoints, read-to-cell assignments, hg19 TA-repeat positions, 10 kb amplicon bins, the plotting script and its figures. These inputs permit direct replay of Figure 5b–f and the count panels of Extended Data Figure 10a. Figure 5g–i uses other cohorts and tools. [Nature article](https://doi.org/10.1038/s41586-026-11048-8) · [Zenodo code, calls and figures](https://doi.org/10.5281/zenodo.21725678)

| Released population | Study role | SRA run | Distinct cells supporting canonical calls |
|---|---|---|---:|
| T0 | Parental starting population | SRR39951683 | 905 |
| 2month_DMSO | Two-month vehicle control | SRR39951682 | 896 |
| 1month_sgFANCM | One-month FANCM depletion | SRR39951680 | 888 |
| 2month_RP2119 | Two-month Polθ helicase inhibition | SRR39951681 | 869 |

The four public paired NovaSeq X runs contain 3,417,643,459 spots. ENA lists one submitted BAM for each run, totalling 331,802,212,414 bytes. Its generated FASTQ fields are empty. The original four-BAM joint caller run was skipped. Repeating it requires the four BAMs, compatible human reference files and a jointly configured calling environment. PRJNA1507177 covers the separate END-seq assay. The Mendeley deposit lists 53 entries, while Zenodo supplies the four inputs for this analysis. [SRA project](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1505691) · [Mendeley study data](https://doi.org/10.17632/2vh4pg9y6n.1) · [Exact sources and restore commands](STUDY-REFERENCES.json)

## Which breakpoints pass the study filters?

The deposited breakpoint table has 193,899 predictions. Requiring both breakends on chromosomes 1–22, X or Y leaves 192,013. The read-to-cell table has 1,420,302 rows. The authors’ script retains the first occurrence of each read comment across the entire table, leaving 710,151 comments with canonical support. Counting conditions with support yields 111,746 predictions in one condition, 66,888 in two, 8,404 in three and 4,975 in four. Only predictions exclusive to one condition enter the figures. [Joint-call audit](STUDY-RESULTS.json)

The Methods require at least three supporting reads for events outside chromosomes 6, 8 and 13. The source defines that subset by requiring both breakends outside those chromosomes. It passes the subset to a plotting function which does not use it. The surviving counts therefore depend on which support field a caller chooses. These are three independently computed interpretations of the Methods. [Author release](https://doi.org/10.5281/zenodo.21725678) · [Counts by condition](STUDY-RESULTS.json)

| Canonical, condition-exclusive predictions | T0 | DMSO | sgFANCM | RP2119 |
|---|---:|---:|---:|---:|
| Before chromosome or support filtering | 40,502 | 34,391 | 23,132 | 13,721 |
| Both ends outside chromosomes 6, 8 and 13 | 33,351 | 28,396 | 16,392 | 10,128 |
| Outside and joint-table `num_reads ≥ 3` | 3,140 | 2,642 | 1,927 | 1,060 |
| Outside and deduplicated supporting comments ≥ 3 | 3,825 | 3,178 | 2,012 | 1,127 |
| Outside and joint-table `num_unique_reads ≥ 3` | 334 | 293 | 37 | 38 |

## Reproducing the published measurements

Figure 5b counts events with both breakends in the same amplicon. Figure 5c/e additionally requires both positions in the bin-derived chromosome 8 display window, 127,430,001–129,010,000 inclusive. The location panels (5d/f) require one or both breakends in that window. Span equals the absolute difference between breakpoint coordinates. The source computes overlap with four END-seq fragile intervals by summing clipped lengths. The independent reader reproduces 1,017 regional events and 256 plotted location rows. [Count and location verification](STUDY-RESULTS.json) · [Retained row-level measurements](STUDY-ARCHIVE.json)

| Measurement | T0 | DMSO | sgFANCM | RP2119 |
|---|---:|---:|---:|---:|
| Same-amplicon deletions, Fig. 5b | 111 | 71 | 23 | 31 |
| Same-amplicon duplications, Fig. 5b | 23 | 24 | 85 | 34 |
| Same-amplicon inversions, Fig. 5b | 181 | 136 | 179 | 225 |
| Chromosome 8 window deletions, Fig. 5c | 83 | 55 | 22 | 30 |
| Window deletions longer than 10 kb | 15 | 14 | 21 | 24 |
| Median fraction of deletion span in fragile regions | 0 | 0 | 0.146592 | 0.084211 |
| Small duplications (span < 5 kb), Fig. 5e | 4 | 2 | 49 | 11 |
| Small duplications with full span in fragile regions | 2 | 0 | 11 | 1 |

**Two published descriptions differ from the executable code.** The Figure 5b/c caption specifies one-sided Mann–Whitney tests. The deposited code runs two-sided tests. Against T0, the Figure 5c results are DMSO U = 2,036, p = 0.181260, sgFANCM U = 371, p = 0.00000104068, and RP2119 U = 809.5, p = 0.000846258. The independent tie- and continuity-corrected calculation and the authors’ library versions agree. In Figure 5e the caption highlights small duplications with at least one endpoint in a fragile region. The script instead uses full-span containment. Both predicates yield 2, 0, 11 and 1 in these four populations. [Exact statistics](STUDY-STATISTICS.json) · [Published caption](https://doi.org/10.1038/s41586-026-11048-8)

The unmodified author script ran under Python 3.9.19 and all nine package versions in the release. All six regenerated SVGs matched the original released figures on the checked counts, including 256 location lines, 36 grouped bar counts and the three Figure 5c significance labels. The companion PDF also regenerated. Extended Data Figure 10a includes both chromosome 8 amplicons and counts 84, 56, 22 and 30 deletions. Its inclusion of two further deletions explains the difference from Figure 5c. [Author replay and versions](STUDY-AUTHOR-REPLAY.json)

## Run the authors’ figure analysis

Use the exact Python 3.9.19 environment listed in the author replay receipt and a fresh output path. The standalone adapter verifies the original archive, runs the authors’ unchanged script, and checks the resulting six SVGs against the deposited numeric results. It publishes the seven figure files only after the checks pass. [Original package versions](STUDY-AUTHOR-REPLAY.json) · [Adapter validation](FIGURE-ADAPTER-VALIDATION.json) · [Scientific use of the six packages](COMPANION-TOOLS.md)

```text
python tools/literature/destruct/run_study_figures.py --archive mmej-ecdna.tar.gz --out p011-new-figures
```

**SKIP3** identifies a missing archive or a missing or mismatched package. Restore the pinned archive or use the interpreter and package versions named in `WARNINGS.md`. **FAIL2** identifies an invalid archive, an existing output path, an original script failure or a failed figure comparison. Inspect the warnings and original stdout/stderr logs for a failed run, then retry in a fresh directory. A successful run retains the comparison results in `comparison.json`.

## Repeat the comparisons

Restore `mmej-ecdna.tar.gz` using its generation-pinned command. In a fresh directory, run the following commands from the repository root, using fresh output paths. The first two checks require only Python’s standard library. Adding `--upstream` to the second verifies against the authors’ recorded statistical package versions. [Source hashes and restore commands](STUDY-REFERENCES.json)

```text
python tools/literature/destruct/study_counts.py mmej-ecdna.tar.gz --out counts.json --region-rows region.tsv --location-rows locations.tsv
python tools/literature/destruct/study_statistics.py region.tsv --out statistics.json
```

To compare a regenerated figure set, unpack the author archive into a fresh directory and rename its existing `figures` directory to preserve the deposited outputs. Create an empty `figures` directory in its place. In the authors’ package environment, run `python make_figures.py` from the extracted `scripts` directory. Pass the original archive and the extracted directory containing `scripts`, `data` and the new `figures` to the replay verifier.

```text
python tools/literature/destruct/study_replay.py mmej-ecdna.tar.gz mmej-ecdna-paper-repo --out replay.json
```
