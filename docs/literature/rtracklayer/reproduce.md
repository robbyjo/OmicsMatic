# Reproduce the rtracklayer comparisons

Use a new Linux working directory. Restore the six files using their generation-pinned commands in [REFERENCE-GCS.json](REFERENCE-GCS.json) and verify their SHA-256 values. Place a project executable JAR named `omicsmatic-0.4.1.jar` and the three rtracklayer validation scripts from `tools/literature/` in this directory.

The comparison uses the following R environments.

- For preparing the study geometry, use R 4.3 with readr, dplyr and GenomicRanges. The T-cell authors’ GENCODE v43 exon table and APRIS principal transcript list are in `public-data.zip`. The helper runs the geometry section from the authors’ deposited figure script.
- For the T-cell comparison, use rtracklayer 1.62.0 and GenomicAlignments 1.38.2. Install magrittr in the private `compare-lib` directory or in that R environment to run the original figure function. The packaged adapter does not use magrittr. [Runtime installation](../../rtracklayer.md)
- The atlas comparison uses rtracklayer 1.72.0 from `/usr/bin/Rscript` and independently runs the authors’ original mapping and join statements under release 1.62.0. The study did not identify a package version. [Authors’ mapping notebook](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/plots/lifting_over_white_SNPs.ipynb)

~~~sh
python3 rtracklayer_reference.py prepare --rscript /path/to/preparation/bin/Rscript
python3 rtracklayer_reference.py reference --rscript /path/to/rtracklayer-1.62.0/bin/Rscript
python3 rtracklayer_compare.py --rscript /path/to/rtracklayer-1.62.0/bin/Rscript
python3 rtracklayer_full_import.py --rscript /path/to/rtracklayer-1.62.0/bin/Rscript
~~~

The T-cell comparison uses the complete deposited stimulated donor 4 MED12-knockout RNA Pol II CTD track, the study’s unfiltered-by-expression pausing geometry, and two signal windows in the IL2RA and KLF2 regions. The published gene-level calculation is tested before donor averaging and subsequent expression or phenotype selection. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8368563) · [Figure script and public gene models](https://zenodo.org/records/13924126)

The facial SNP input contains all records from segment 1 in White et al.’s public suggestive-association release. The preparation step prefixes each deposited chromosome number with `chr`, leaving its build and position unchanged. This is an independent public input to the atlas method. The authors’ exact filtered nose/jaw and genome-wide input files are not deposited in the linked notebook. Controls also exercise a reversed chain, a split interval, a gap, an unchained chromosome and a repeated rsID join. [White study data, version 2](https://doi.org/10.6084/m9.figshare.9824774.v2)

For the full import comparison, install pyBigWig 0.3.24 and NumPy 1.26.4 in a private Python 3.12 environment. It walks the source BigWig with an independent reader, converts its zero-based starts to one-based coordinates, and compares scores at the file’s native float32 precision.

The comparison checks every signal interval and score, every atlas table row, and all per-gene overlap counts and pausing indices. The numeric tolerance allows for text formatting of floating-point values. The test runner also checks the failure and skip exit codes before writing `comparison.json`. [Results](QUALIFICATION.json)
