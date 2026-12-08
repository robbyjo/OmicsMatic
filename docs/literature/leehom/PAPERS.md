# leeHom in the 250-paper review

Two Nature papers report adapter removal and paired-end read merging with leeHom before alignment. Both are ancient-human studies. The catalog audit verifies each of the 250 frozen XML digests. [Corpus roles](SOURCE-ROLES.json)

## Ranis and Zlatý kůň (P025)

The authors specify v1.1.5 and describe assigning merged sequences to libraries by index before mapping. The table below totals all numerical rows in each supplementary assay sheet. The shallow-shotgun sheet includes six control rows. A library can appear in more than one assay. [Article](https://doi.org/10.1038/s41586-024-08420-x) · [Original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/41586_2024_8420_MOESM3_ESM.xlsx)

| Supplement | Library rows | Sequenced fragments | Merged sequences | Fragments ≥30 bp |
| --- | ---: | ---: | ---: | ---: |
| S1.2, shallow shotgun | 68 | 290,713,707 | 281,545,037 | 158,751,110 |
| S1.3, 1240k capture | 25 | 560,616,372 | 553,388,688 | 440,180,362 |
| S1.4, archaic admixture capture | 17 | 425,223,418 | 415,817,239 | 329,712,676 |
| S1.5, Y-chromosome capture | 8 | 189,689,360 | 187,917,726 | 165,137,628 |

All 118 numerical rows pass the progression from sequenced to merged to length-filtered. Ten complete screening BAMs passed the ENA MD5 check. Eight matched the corresponding S1.2 count of unique mapped fragments at least 30 bp long with mapping quality at least 25. ERR13475340 contained 6,913 eligible fragments against 4,293 in S1.2. ERR13475347 contained 6,367 against 3,587. Both BAMs contained unique query names throughout. [Whole-file and workbook audit](STUDY-WHOLE.json) · [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJEB78725)

All 120 runs list submitted BAM and index files. Eight have derived paired FASTQs and a larger singleton FASTQ. Seven of those eight submitted BAMs contained eligible complete mates in the measured ranges. We restored 237 surviving pairs to sequencing orientation and ran v1.1.5. The default settings merged 29 and retained 208 as pairs. The `--ancientdna` sensitivity merged two and retained 235 as pairs. All merged outputs were at least 30 bp. The publication leaves the historical profile unspecified. These measurements apply to residual pairs in mapped deposits. [Source comparisons](STUDY-REPLAY.json) · [Archive inventory](STUDY-EVIDENCE.json)

## Shimao (P071)

The paper reports a minimum overlap of 11 bp and retention of merged reads at least 30 bp long. For equal-length pairs under the historical ancient-DNA mode, the shortest tested partial overlap is 11 positions. The original calculation also requires at least ten matching bases and likelihood support. The 30-bp threshold is a downstream retention step. [Article](https://doi.org/10.1038/s41586-025-09799-x) · [Historical overlap calculation](https://github.com/grenaud/leeHom/blob/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e/src/MergeTrimReads.cpp#L1245)

The public archive lists 396 BAMs. We attempted a bounded prefix for every file. The 163 readable headers included 98 mapped and 65 unmapped archives. The unmapped archives contained paired residuals. In 156 BAMs, 157 direct leeHom program records identified revision `fa36f20cd8720ebb596c155a8ea1bdd716a7e69e`, ancient-DNA mode, custom forward and reverse adapters, and 13 chimera entries. Of those records, 153 included `--allowMissing` and four omitted it. Seven other BAMs recorded the predecessor `mergeTrimReads` with an unspecified version. The remaining 233 bounded retrievals were unavailable. [Archive](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA008688) · [Option census](STUDY-EVIDENCE.json)

Five unmapped BAMs supplied 1,880 complete, primary, nonfailed residual pairs. The exact historical multithreaded source with the recorded adapters and options kept all 1,880 unmerged. The historical multithreaded FASTQ tally increments its total in both worker and output paths without synchronization. Its printed total can approach twice the number of clusters and can lose increments. The 1,880-pair denominator comes from matching mate names in the inputs and output channels. Its BAM and FASTQ output channels, sequences and qualities agreed. These deposited files had already passed through leeHom. The earlier mate sequences underlying their merged singletons are unavailable. Three complete mapped BAMs passed the source MD5 check. All 258,349 of their records were singletons at least 30 bp long, consistent with the reported downstream filter. [Historical replays](STUDY-REPLAY.json) · [Complete-file audit](STUDY-WHOLE.json)

## Reproduction and limitations

Across the 19 nonempty cross-format comparisons, every read remained in the same output channel and every Phred score agreed. All 35 differing P025 consensus bases occurred at equal-quality, contradictory mate bases, and each output call agreed with one of the mates. [Mismatch audit](STUDY-EVIDENCE.json)

**Incomplete downloads.** The selected complete-file audit recovered 13 of 16 BAMs. ENA runs ERR13475334 and ERR13475352 and GSA-Human run HRR2726723 did not pass complete retrieval. No complete eligible pair was available in the measured ERR13475332 prefix, so its residual-pair analysis was skipped. To extend the check, restore the indicated file from its archive, verify its size and MD5, and rerun `study_whole.py`. Reproducing the historical merge rate requires the original pre-merge mates for that library. The surviving paired fraction cannot supply this denominator. [File-level outcomes](STUDY-WHOLE.json) · [Generation-pinned study references](STUDY-REFERENCES.json)

Prepare paired reads with `study_controls.py` and pysam 0.23.3. Run both original releases with `study_replay.py`, then verify channels, bases and qualities with `study_evidence.py`. The supplementary table audit uses openpyxl 3.1.5. Original read material and sequence-level outputs belong in private storage. [Control preparation](../../../tools/literature/leehom/study_controls.py) · [Historical replay](../../../tools/literature/leehom/study_replay.py)
