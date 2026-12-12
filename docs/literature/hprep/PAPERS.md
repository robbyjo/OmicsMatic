# P046 human cortex PLAC-seq reproducibility

Jones and colleagues used HPRep to assess H3K4me3 PLAC-seq biological replicates in four developing human cortex populations. Extended Data Fig. 1f shows a 12-library heatmap. The Methods report correlations above 0.9 for biological replicates after sampling approximately 10 million usable reads per library. The authors subsequently pooled replicates and sampled approximately 60 million usable contacts per cell type for MAPS loop calling. These are separate analyses with different input populations. [Article](https://doi.org/10.1038/s41586-026-10987-6) · [Figure audit](P046-FIGURE.json) · [Original MAPS study results](../maps/PAPERS.md)

## Inputs that can be recovered

Supplementary Table 1 and the 4DN experiment aliases identify the same twelve libraries. The deposited processed 4DN contact lists are paired, GRCh38-mapped positions. The same experiment sets offer processed `.hic` and `.mcool` matrices. The historical HPRep expected and normalized replicate counts require the original HPRep outputs. The public WashU browser tracks give significant interactions pooled by cell type. The 4DN portal groups these experiments under HiChIP, while the paper calls the assay PLAC-seq. [Library crosswalk](P046-LIBRARIES.tsv) · [4DN example](https://data.4dnucleome.org/experiment-set-replicates/4DNESHHY41CA/) · [Public-source inventory for all twelve libraries](P046-SOURCE.json)

| Cell population | Library IDs |
| --- | --- |
| Microglia | IJ361, IJ375, IJ394 |
| Oligodendrocyte precursor cells | IJ351, IJ372, IJ374 |
| Outer radial glia | IJ356, IJ363, IJ385 |
| Ventricular radial glia | IJ362, IJ373, IJ386 |

**Historical replay requires the authors’ sampled contact roster, mapped read-end spans, per-replicate normalized inputs, smoothing selection and unrounded matrix.** The heatmap provides a color scale without printed pairwise coefficients. The source workbook records the sampling ratios for yield equalization in the pooled downstream analysis. The paper’s raw sequencing reads require controlled access through NeMO. All inputs used here came from publicly released processed contact lists and reference coordinates. [Study data access](https://assets.nemoarchive.org/dat-poyuhj7) · [Author code](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/tree/353b9a93ec420b20c7cf2e2f3949e36759a3af04)

The original figure embeds the heatmap and its color scale in a single JPEG. A conservative source-image check placed 8 of the 12 within-type pairs above the displayed 0.9 threshold and 4 in an indeterminate range. Of 54 between-type pairs, 5 were above, 31 below and 18 indeterminate. The test allows 25 intensity levels of difference per RGB channel and treats the full height of the printed 0.9 label as uncertain. Two off-diagonal cells share the maximum displayed color. Each color represents a range of possible coefficients. The audit includes results at narrower color tolerances and the script can emit the 66 pair classifications. [Source-image threshold audit](P046-FIGURE-THRESHOLDS.json) · [Reproduce the classifications](../../../tools/literature/hprep/study_figure_colors.py)

## Reconstruct the public cohort

The 12 complete 4DN processed pairs files total 19,378,210,316 bytes. The reader requests the exact compressed chromosome-pair blocks listed in the released Pairix 004 indexes. The selected groups cover every cis pair on chromosomes 1–22, including both chromosomes in the separate observed-depth comparison. Reading the first and final virtual offsets excludes neighboring chromosome-pair records in the boundary blocks. The two source archives have disjoint coverage. The authentic universal anchor BigBed already has a verified reference generation from the MAPS audit. [Public reference inventory](P046-CONTACT-REFERENCES.json) · [P046 universal anchor source](https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/Anchor.Merged.9.7.23.final.bb) · [Arima hg38 5-kb genomic covariates](https://github.com/HuMingLab/MAPS/blob/0dfac91b74f465f49b130ef3007de1857d62ba66/Arima_Genomics/genomic_features/hg38_F_GC_M_arima_5Kb_el.txt)

The balanced reconstruction uses an explicit definition of an eligible contact. Each contact must be autosomal and cis, have 5′ positions at least 1,000 bp apart, fall in different 2-kb bins at most 1,000 bins apart, and have a universal peak at one or both ends. Coordinates are converted to zero-based BED for binning. The 889,681,555 observed autosomal cis contacts included 304,824,669 qualifying contacts. All twelve libraries had at least 10 million qualifying contacts. The smallest eligible pool was IJ356 with 12,206,628 contacts and the largest was IJ372 with 36,220,782. The sampler selects exactly 10,000,000 qualifying contacts in each library, 120,000,000 in total. Each library receives its own seed, 20,261,212 plus the integer part of its IJ identifier. A second deterministic random stream retains other contact classes at the same library-specific sampling fraction. Those contacts supply short-read enrichment and appropriately sampled additional contacts at the coarser model resolution. The complete candidate counts, selection hashes and study roster make this new draw reproducible. [Study preparation and independent checks](P046-STUDY.json)

The model uses a 5-kb grid admitted by the original HPRep command and a 1-Mb testing window. The study analysis scripts document 2-kb bins and a 2-Mb range for MAPS loop calling. The one-base representation of each longer read end uses its reported 4DN position. Short-read enrichment uses the span between reported positions. A preliminary comparison retains all observed inputs separately for physical chromosomes 1 and 21; chromosome 21 was temporarily labeled chr1 for the single-chromosome source operation and keeps its true endpoint coordinates. The primary complete-autosome runs preserve all 22 chromosome labels. The authors’ historical HPRep configuration and sampled read identities remain unavailable. [Original HPRep code](https://github.com/yunliUNC/HPRep/tree/e4182f2cd828cfba46c9587a3894f752fafbfa82) · [Released study MAPS scripts](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/tree/353b9a93ec420b20c7cf2e2f3949e36759a3af04/DataProcessing/PLAC-seq)

The unmodified HPRep region splitter constructs source AND and XOR contact tables from these mapped end positions, the study peaks and matching Arima effective-length, GC and mappability covariates. The complete cohort produced 528 tables and 31,423,885 regression-input rows. The two observed-depth chromosome controls produced another 48 tables with 5,459,103 rows. The original `find_anchor_bins.R` agrees with the reconstruction at every one of the 31,045 autosomal 5-kb anchor bins. The original anchor file has the header `chr, start, end` as tab-separated fields. The separate sampler uses the tested 2-kb eligibility definition above. [Original tool usage](ORIGINAL.md) · [Native scoring](NATIVE.md)

The native analysis selected smoothing width 6 for the depth-matched libraries. Across 22 autosomes, the 12 within-cell-type library pairs yielded 264 chromosome-specific scores with a median of 0.907, and 201 exceeded 0.9. The 54 between-cell-type pairs yielded 1,188 scores with a median of 0.806, and 152 exceeded 0.9. Each heatmap cell in Extended Data Fig. 1f represents one library pair. The authors did not specify how they combined chromosome scores or publish the underlying matrix, so the chromosome-level results cannot verify individual heatmap values. [Measured group comparisons](P046-GROUPS.json) · [Published panel audit](P046-FIGURE.json)

## Reproduce input preparation

Set `study` to a new writable directory, `hprep_source` to the original pinned checkout, and `splitter` to its `bin/HPRep/split_and_xor.py` file. The Python environment needs NumPy, pandas and pyBigWig. The selection program needs a C++17 compiler and zlib. The workflow emits study-derived files locally and supports restoring the verified original source ranges from the project reference custodian. The source preparation uses separate directories for each analysis.

```sh
scripts=tools/literature/hprep
python "$scripts/study_register.py" metadata --study "$study"
python "$scripts/study_ranges.py" --study "$study" --maps-study-pairs tools/literature/maps/study_pairs.py
python "$scripts/study_register.py" index --study "$study"
python "$scripts/study_autosomes.py" "$study"
python "$scripts/study_prepare.py" --study "$study" --splitter "$splitter" --workers 4
c++ -std=c++17 -O3 "$scripts/study_depth.cpp" -lz -o "$study/study_depth"
python "$scripts/study_whole.py" --stage "$study" --splitter "$splitter" --workers 4 --stage1
python "$scripts/study_check_depth.py" "$study"
Rscript "$hprep_source/bin/HPRep/find_anchor_bins.R" "$study/full-depth/study-autosomal-peaks.bed" 5000 22 "$study/autosomal-anchors"
```

For an offline run, obtain the four immutable reference objects listed in [P046-CONTACT-REFERENCES.json](P046-CONTACT-REFERENCES.json) from the project custodian. Use their original basenames. The restorer checks the object SHA-256 values and all archived member sizes and checksums, then assembles the study directory needed by the two preparation commands. With `--verify-only` it validates the inputs without writing a second copy. The complete four-object check passed. A separate small control reconstructed the directory layout and confirmed that a corrupted object leaves the destination unpublished.

```sh
python "$scripts/study_restore.py" --references docs/literature/hprep/P046-CONTACT-REFERENCES.json \
  --bounded "$refs/P046-public-4DN-chr1-chr21-ranges.zip" \
  --additional "$refs/P046-public-4DN-additional-autosomal-ranges.zip" \
  --anchors "$refs/P046-anchors.bb" --features "$refs/hg38_F_GC_M_arima_5Kb_el.txt" --out "$study"
```

From the restored directory, resume the command sequence at `study_prepare.py`. The four original inputs and the emitted scientific selection ledgers have separate checksums.

The source anchor utility writes `autosomal-anchors.txt` with its header. Each `full-depth/IJ*/READY.json` records the emission hashes and row counts for the 44 original AND and XOR tables from one library. Use all original expected-count and anchor inputs for scoring. The 4DN data carry their source laboratory's [data-use guidance](https://data.4dnucleome.org/experiment-set-replicates/4DNESHHY41CA/).

The private study archive retains the exact 528 depth-matched model inputs and 48 observed-depth model inputs used for the comparison, together with the library quality counts, configurations and sampling records. All 672 members were read back and their hashes verified. [Input archive inventory](P046-SOURCE-INPUT-ARCHIVE.json)
