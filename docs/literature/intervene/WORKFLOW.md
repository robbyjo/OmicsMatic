# Intervene genomic interval comparisons

Use OmicsMatic’s native Java `intervene venn` or `intervene upset` commands to count intersections, save matching BED records and draw the corresponding plot. The reference implementation for these commands is Intervene 0.6.5. The three cataloged papers did not report a version. [Original release](https://github.com/asntech/intervene/releases/tag/v0.6.5) · [Paper-specific sources](SOURCE-ROLES.json)

## Run the command

Supply tab-delimited BED files on the same assembly, in the intended order. Plain and gzip-compressed inputs are accepted. Set `OMICS_JAR` to the executable built from this checkout. Each command writes to a new output directory.

```sh
java -jar "$OMICS_JAR" intervene venn -i control.bed treatment.bed \
  --names Control,Treatment --save-overlaps -o venn-results
java -jar "$OMICS_JAR" intervene upset -i A.bed B.bed C.bed D.bed \
  --names A,B,C,D --save-overlaps --figsize 5 3 -o upset-results
```

`intersections.tsv` reports each nonempty membership mask, the corresponding set names, and a count that can be zero. With four inputs, `1100` counts records from A that overlap B and overlap neither C nor D. Each qualifying A record contributes once even when several B records overlap it. Duplicate A records count individually. For `1110`, the B and C matches may occupy different parts of the same A record. Reordering files can change counts because it changes which set supplies the records.

`--save-overlaps` writes complete contributing records under `sets/`. `--overlap-thresh N` sets the minimum **number of records required to save a subset file**. The default genomic overlap uses at least one shared base. Venn supports two through six sets. UpSet supports two through twenty sets. Its complete table has `2^n − 1` rows for `n` sets. `--ninter` limits the bars shown, and `--showzero` includes zero-size intersections in the plot ordering. Use `--figtype pdf`, `svg` or `png` to select a figure. [All command options](../../../src/main/java/org/jlinalg/cli/InterveneCli.java)

UpSet’s set-size bars sum the weights of the displayed set’s membership across the full intersection table. A single genomic record can overlap several records from another set, so these totals can differ from the original BED row counts. Venn region labels give the exact computed counts. Its fixed upstream shape layout gives each mask a location and does not encode relative count by area. The Java renderer produces its own vector graphics and typography. [Venn layout attribution](../../../src/main/resources/org/jlinalg/plot/intervene/LICENSE-Intervene.txt)

## Paper uses and verification

The published Java build and Intervene 0.6.5 agreed across 13 paired comparisons covering 563 mask counts and 306 saved BED files. The comparisons check record order, duplicate multiplicity and the masks displayed in UpSet plots. They include every supported Venn layout (two through six inputs) and an eight-input UpSet control corresponding to the number of cell lines in P169's accessibility panel. [Complete comparisons](ORIGINAL-COMPARISON.json) · [Tested package](BUILD.json)

- **P013.** The authors used Venn and saved shared peak records across conditions under a one-base overlap rule. The study-specific comparison identifies the factor, condition, window and assembly for each available source. [P013 controls](P013.md)
- **P046.** The four public cortical-glia cCRE tracks match all 267,844 cell-type rows in Supplementary Table 2. Both the original and native commands reproduce the four numerical singleton counts in Figure 1e and the ranking of all 15 membership columns. [Inputs, commands and figure comparison](P046.md)
- **P169.** Supplementary Figure 9 shows seven UpSet panels for accessibility, CTCF and five histone marks across colorectal cell lines. Historical peak replay requires access to the original EGA BEDs plus the cell-line/target mapping. [Supplementary caption](P169-CAPTION.json) · [Peak releases and access](../nfcore-p169/EGA-DATASETS.md)

## Warnings and required actions

**SKIP3 (exit 3)** identifies a missing or unreadable input. Supply the indicated BED file. These two Java operations run without a separate Python, R or BEDTools installation. For an independent upstream comparison, use the pinned environment documented in the original-software guide. [Original environment and checks](ORIGINAL.md)

**FAIL2 (exit 2)** identifies a malformed BED, conflicting option, incompatible coordinate, or output problem. Check the specific diagnostic and select a new output directory. For a scientific discrepancy, retain the input order, original coordinates and complete `intersections.tsv`, then compare the saved BED records for the affected mask. [Full software comparison](ORIGINAL-COMPARISON.json)

## Retained results and cleanup

The authorized Linux host retains six computed study result bundles under `/home/joehanesr/omicsmatic-private/analyses/intervene065-20261206`. Their manifest identifies 171 logical files. The private original runtime remains available for replay. After publication, the retained outputs and all 33,270 runtime entries passed full verification. Temporary build, replay and reference files were retired. [Linux cleanup](CLEANUP-LINUX.json) · [Windows cleanup](CLEANUP-WINDOWS.json) · [P046 reference restoration](P046-REFERENCE-CLEANUP.json)
