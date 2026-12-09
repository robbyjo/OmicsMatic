# MatchIt in the MosCoverY study

Timonina and colleagues selected autosomal exon intervals to normalize sequencing coverage in Y chromosome exons. The matching variables were GC fraction and interval length. The method is reported in P216 and is the only explicitly named MatchIt use identified in the 250 frozen articles. The authors cite the R package without a version. Their public MosCoverY v1 release contains an original fitted MatchIt object as well as a separate final xGen reference design. [AJHG Methods](https://doi.org/10.1016/j.ajhg.2025.08.016) · [Full-corpus attribution](SOURCE-ROLES.json) · [Archived source release](https://doi.org/10.5281/zenodo.14205915)

## Reproducing the authors’ saved matching run

The released script fits a logistic propensity score for Y-exon status using two-decimal GC fraction and length. It runs nearest-neighbor matching without replacement, requests up to 100 controls per Y exon, discards controls outside the treated score range and uses standardized covariate calipers of 0.01 for GC and 5 for length. These correspond to approximately 0.000831 GC fraction and 1,203 bp in the saved run. [Authors’ matching script](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/2_match_autosomal_exons.R) · [Independent choice and weighting checks](NEIGHBOURS.md)

The authors’ source workspace contains 184 Y exons and 45,985 candidate autosomal exons. These coordinates and their order agreed with the two archived candidate tables. Of the 45,985 controls, 6,514 were discarded for lack of common support. The final match matrix contains 18,114 distinct autosomal controls. Among the 184 Y exons, 179 received 100 controls, and the other five received 1, 42, 43, 43 and 85. The native Java implementation and the packaged upstream releases 4.5.5, 4.6.0 and 4.7.2 agreed on all 18,114 saved control identities and matching rounds. [Historical fit comparisons](STUDY-COMPARISON.json)

**Check unit weights before using MatchIt 4.6.0 output.** In its original results for this study, 17,831 control-level subclass values conflict with the same run’s match matrix. Only 28,056 of the 46,169 unit weights agree with the saved historical fit at the tested tolerance. The largest absolute weight difference is 97.46. Native Java and upstream 4.5.5 and 4.7.2 reproduce the historical unit membership and weights within tolerance. For those using 4.6.0 results, review pair membership before relying on subclass summaries or weights. The upstream changelog records a subclass-membership fix in 4.7.0. [Comparison](STUDY-COMPARISON.json) · [Upstream release notes](https://kosukeimai.github.io/MatchIt/news/index.html#matchit-470)

The exon model can be rebuilt independently from sequence. The script calculates length as `end-start`, while Biostrings reads both endpoints with one-based inclusive coordinates for GC. The Broad GRCh38 reference and R’s two-decimal rounding reproduced all 46,169 saved GC fractions. Reading those same coordinates as ordinary half-open BED intervals reproduced 25,994. Python’s default rounding reproduced 46,047 with inclusive extraction. Preserve the source convention when rebuilding study inputs. [Generation, full-sequence checksum and GC checks](STUDY-GC.json)

## Reconstructing the published xGen design

The tagged xGen grouped BED and Table S1 agree on the order, coordinates and subclasses of all 17,204 intervals. They comprise 173 Y exons and 17,031 autosomal controls. The saved R object uses 184 Y exons, of which 171 also occur in Table S1. A control matches a published pair below only if both the Y and autosomal coordinates agree. [Tagged grouped BED](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/resources/exome_capture_matched_intervals.groups.bed) · [Published Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/mmc2.xlsx)

| Input and rule | Candidate autosomes | Y exons | Produced pairs | Published S1 pairs recovered |
| --- | ---: | ---: | ---: | ---: |
| Authors’ saved matching object | 45,985 | 184 | 18,114 | 12,827 of 17,031 |
| Published Y intervals with the released script’s count filter | 45,985 | 173 | 17,010 | 13,368 of 17,031 |
| Published Y intervals with missing counts retained when every recorded count passes | 47,810 | 173 | 17,031 | 17,031 of 17,031 |

The source script requires observed gain and loss counts both at most 10. Table S1 includes 867 control intervals this condition excludes. They all exist in the raw exon count table. Of these, 449 have a missing gain count and 418 have a missing loss count, with the other recorded count at most 10. Applying the alternative missing-count rule to **every candidate** admitted 1,825 additional autosomal exons. With the 173 published Y targets, both packaged native Java and MatchIt 4.7.2 then reproduced every Table S1 pair with zero extra pairs. This reconstructs the published panel under an explicit input rule. The released script and paper do not document applying that missing-count rule. The paper describes fewer than 10 gain/loss events, whereas the released code allows 10. [Complete pair comparisons and candidate preparation](STUDY-PANELS.json) · [Gain/loss count source](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/resources/xgen_plus_spikein.GRCh38.mcas.count.bed)

The four journal tables contain 68,790 interval rows. Table S1 has five xGen Y exons with fewer than 100 listed controls. Table S3 includes a SureSelect v5 Y exon with zero listed controls. The Agilent Custom v2 table repeats five Y–control coordinate pairs. The comparison preserves these rows. The public v1 repository supplies the pre-match candidates for the xGen example. The other three kits are verified from their published final tables. [All four kit inventories](STUDY-PANELS.json)

## Repeat the study checks

Use the pinned public data and restore the study stage from the project root.

```sh
s=tools/literature/matchit
d=docs/literature/matchit
python3 "$s/study_references.py" restore study "$d/STUDY-REFERENCES.json"
Rscript --vanilla "$s/study_inputs.R" study/source new-historical-exons
python3 "$s/study_gc.py" study/empirical/inputs/exons.tsv gc-counts.tsv study-gc.json
python3 "$s/study_final_inputs.py" study new-final-y
python3 "$s/study_missing_counts.py" study new-missing-counts
java -jar "$OMICS_JAR" matchit nearest --data study/empirical/inputs/exons.tsv \
    --id id --treatment chrY --covariates GC,length --ratio 100 --discard control \
    --calipers GC=0.01,length=5 --out saved-run-java
```

The same command accepts `study/empirical/final-y/exons.tsv` or `study/empirical/missing-counts/exons.tsv`. Use a fresh output directory for each run. For the original R matching engine use the version-specific setup, then run the comparison with `study_compare.py` or `study_panels.py`. Each script’s command-line help lists the expected result paths. The full sequence check streams the immutable public Broad FASTA and validates the complete 3,249,912,778-byte object. Study inputs and the projected exon tables have verified GCS generation and checksum records. [Original runtime](ORIGINAL.md) · [Reference recovery records](STUDY-REFERENCES.json)
