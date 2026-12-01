# Complete selected capture test data

These are byte-exact selected data exports from the project's original eager
2.4.4/private GATK 3.8-1 control (53 tasks). `SOURCE.json` records nine original
file identities and the earlier export/contract identities. No program, image,
complete private engine tree or biological study result is included.

All three complete single-sample VCFs have 16,770 rows, matching every position
of the retained NC_007596.2 reference. Preserve original no-calls, filters and
AD=0/DP>0 values. `EXPECTED.json` contains complete independent counts and
ordered-data-row SHA256 digests (UTF-8 with LF). The separate synthetic FASTQ
contains every 75-base reference window with the declared T>A change at 1001.

Run `tools/literature/eager_capture_reference.py` from a checkout to verify all
original byte pins, counts, row digests and every synthetic read. This does not
rerun GATK or establish complete EAGER or biological equivalence.
