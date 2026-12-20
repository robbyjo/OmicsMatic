# Edit tissue and biopsy regions on classic Visium slides

For P087 RNA matrices and the user-supplied LoupeR 1.1.4 runtime, see [single-cell preparation and export](literature/louper-export.md). The commands below concern Visium images.

`loupe-tools` opens an offline image editor for a registered classic Visium capture area. Supply its Space Ranger positions, scale factors and corresponding PNG or JPEG preview. Add the original Loupe alignment JSON to edit its tissue mask or refit its fiducials. The original files stay available for comparison. [10x manual alignment workflow](https://www.10xgenomics.com/support/software/space-ranger/2.1/analysis/inputs/image-fiducial-alignment)

```sh
java -jar omicsmatic.jar loupe-tools --method edit \
  --positions tissue_positions_list.csv --alignment original.json \
  --image tissue_hires_image.png --resolution hires \
  --scalefactors scalefactors_json.json --out review
```

Open `review/results/editor.html` beside its preview image. Click individual spots, draw a circle, or finish a polygon. Select a tissue action or enter a region name to assign biopsies. Only tissue spots can receive a region. Later actions take precedence on overlap. Excluding a spot clears its region. Use **Save selection JSON** to retain the edit history. **Export region barcodes** saves a two-column CSV for downstream selection.

```sh
java -jar omicsmatic.jar loupe-tools --method apply \
  --positions tissue_positions_list.csv --alignment original.json \
  --edits selection.json --out reviewed
```

The results include the updated positions, selected barcodes and region assignments. A supplied classic alignment also produces `results/alignment.json`. The position table accepts both the legacy headerless CSV and the current header. With positions alone, export barcodes and regions directly.

## Refit fiducials

Use the landmark tool to select a fiducial and its observed image location. Export matches for at least two distinct fiducials. Use several well-separated points for an interpretable residual. Open a fresh editor using the original inputs plus `--landmarks matches.tsv`. Inspect the overlay, then edit tissue and save the selection. Pass **the same landmarks file** when applying those edits. The fit estimates translation, rotation and uniform scale, preserves orientation, and records residuals in full-resolution pixels. The tab-separated columns are `row`, `col`, `image_x` and `image_y`.

## Warnings and required actions

- **Start from the same capture area and the same image.** Confirm the preview, resolution and scale factors visually. Use the original microscope image associated with the alignment for downstream Space Ranger. Changing its appearance in the preview can hide a mismatch. Edits are tied to the position, alignment and landmark inputs.
- **Use the original registration workflow for Visium HD, dual-image CytAssist, new slide layouts and local warps.** For fluorescence, supply the registered channel or composite as PNG or JPEG. Inspect the projected fiducials before accepting a new fit.
- **Inspect discrepancies and empty selections.** If tissue flags differ between the position table and original alignment, the alignment supplies the starting mask. Read `WARNINGS.md`. Exit 2 reports invalid or mismatched inputs. Correct the named input and choose a fresh output directory.
- **Published biopsy boundaries matter.** The colorectal study released the slide image and spot positions. Reproducing its original assignments requires the authors’ region boundaries or barcode list. The two demonstration regions exercise the export. [Study](https://doi.org/10.1038/s41588-026-02673-0)

Two public cortex alignments agreed with the deposited Space Ranger tissue flags for all 9,984 spots. The maximum coordinate difference was 0.5 full-resolution pixels. On these slides and a public colorectal slide, every edited assignment agreed with an independent calculation, and browser and Java region CSVs matched byte for byte. The comparison used deposited Loupe files and Space Ranger outputs. The proprietary desktop application and downstream Space Ranger ingestion of edited JSON were untested. [Qualification](literature/loupe-tools/QUALIFICATION.json) · [Reproduction](literature/loupe-tools/reproduce.md) · [Five paper methods](literature/visium-matrix/LOUPE-BROWSER-SOURCE-ROLES.json)
