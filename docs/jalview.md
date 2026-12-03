# Jalview alignment conservation and visualization

The `jalview` command accepts a multiple sequence alignment in FASTA format. Its native Java operation scores protein alignment columns using the Jalview 2.11.3.2 conservation method. Its rendering operation launches the original Jalview executable JAR and exports an annotated alignment as SVG. [Jalview release archive](https://www.jalview.org/development/archive/version-2_11_3_2/) · [Jalview publication](https://doi.org/10.1093/bioinformatics/btp033)

## Protein conservation

```sh
java -jar omicsmatic-0.4.1.jar jalview --method conservation \
  --fasta proteins-aligned.fa --window 5 --max-gap-percent 25 --out scores
```

Open `scores/results/conservation.tsv`. Columns are numbered from one and include alignment gaps. Ten physicochemical properties contribute to the score. Residue classes observed in at most 3% of rows do not enter the property comparison. Jalview tests identity across all observed nongap residues. A score of 11 (`*`) denotes identity with all ten properties conserved. A score of 10 (`+`) denotes ten conserved properties across different residues. Digits represent the number of conserved properties. A dash with numeric score zero denotes a column at or above the gap cutoff, while the symbol `0` denotes zero conserved properties in a scored column.

The window mean uses numeric scores in a complete, centered, odd-length window, including zeros. Each end is marked `NA` where that window extends beyond the alignment. A window of one gives the unsmoothed numeric scores. The default five-column window is an explicit OmicsMatic convention for the sliding-window view. The yeast authors reported a five-residue window and did not specify its end handling. [Study methods and Figure 5](https://doi.org/10.1038/s41586-025-09834-x)

## Alignment image

Download the 2.11.3.2 executable JAR and check its SHA-256. The persistent runtime on the authorized Linux host is in `$HOME/.local/opt/omicsmatic/jalview-2.11.3.2/jalview.jar`. Native scoring requires only OmicsMatic. [Official executable JAR](https://www.jalview.org/getdown/release/jalview-all-2.11.3.2-j1.8.jar)

```sh
curl -fL https://www.jalview.org/getdown/release/jalview-all-2.11.3.2-j1.8.jar -o jalview-2.11.3.2.jar
echo '6d13dfdbf3b9831b685cc7ca38a461667392ae0a35a89d24777b91cd18dd47b5  jalview-2.11.3.2.jar' | sha256sum -c -
java -jar omicsmatic-0.4.1.jar jalview --method render --jar jalview-2.11.3.2.jar \
  --alphabet protein --fasta proteins-aligned.fa --out view
```

Open `view/results/alignment.svg` in a browser to inspect the alignment. Use `--alphabet dna` for a nucleotide alignment. The option controls accepted symbols and selects Jalview's nucleotide or Clustal colors. Jalview selects annotation tracks according to the sequences it detects. The program uses a private preferences directory, disables web service discovery, and waits up to 300 seconds by default. Set `--timeout` in seconds for a larger alignment.

**Warnings and required actions**

- **Exit 3, rendering skipped.** Download the qualified JAR or point `--jar` to the matching installation. The reason appears on standard error and in `WARNINGS.md`.
- **Exit 2, invalid input or failed analysis.** Use aligned FASTA rows of equal length, unique headers, and an unused output directory. Check `WARNINGS.md` and `jalview.log` when present. A failed render publishes no image.
- **Manual removal of misaligned columns requires a recorded decision.** The mucin study reports Jalview 9.0.5. That version could not be identified in the official archive. Its original removal coordinates are needed to repeat the downstream tree analysis. Preserve the original alignment and a numbered mask when curating new data. [Mucin study](https://doi.org/10.1016/j.ajhg.2024.06.007) · [Release archive](https://www.jalview.org/development/archive/)

## Study comparison and recovery

All 19 conservation bars checked in Extended Data Fig. 7a of the Mge1 study agreed with OmicsMatic and original Jalview for the ten yeast rows. The first 19 columns were transcribed visually, and scores were read from the bar heights in the published figure. The two published source workbooks contain other panels. Reproducing the entire Mge1 curve requires the complete alignment. The 932-column receptor reference and three 100-column boundary comparisons agreed with original Jalview for every symbol, numeric score and derived window mean. Three SVGs matched direct Jalview exports byte for byte on the qualification host. [Study and source data](https://doi.org/10.1038/s41586-025-09834-x) · [Receptor alignment](https://www.jalview.org/examples/estrogenReceptorProtein_aln.fa) · [Qualification record](literature/jalview/QUALIFICATION.json)

The apoB100 study used UniProt BLAST for the alignment and Jalview for visualization. Its linked analysis repository contains structural and crosslink data. Recreating its published view requires the alignment used by the authors. [Paper](https://doi.org/10.1038/s41586-024-08467-w) · [Authors’ code and data](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/tree/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391)

Each reference has a generation-pinned restore command, byte count and checksum. Restore the references to one directory. With the JDK available, run `python3 tools/literature/validate_jalview.py OMICSMATIC_JAR JALVIEW_JAR REFERENCE_DIR NEW_OUTPUT` to repeat the comparisons. The figure transcription and bar reader can be rerun with `python3 tools/literature/jalview_figure.py study.pdf REFERENCE_DIR` using pypdf and Pillow. The manuscript figure is credited to the study authors under CC BY 4.0. [Reference recovery records](literature/jalview/REFERENCE-GCS.json) · [Manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618714/)
