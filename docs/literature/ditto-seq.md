# Native dittoSeq views for human single-cell data

[P040](https://doi.org/10.1038/s41586-026-10954-1) used dittoSeq to display an existing Ki-67-corrected UMAP and summarize cell composition. [Figure 1](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L22-L29) used the original cell order. [Supplementary Figure 1](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/FigureS1.Rmd#L116-L156) used randomized drawing order for patient and location plots. The authors do not specify the historical package version or seed in those calls. This Java command uses [dittoSeq 1.21.1](https://github.com/dtm2451/dittoSeq/tree/7727ea80a10d9c20e0ed43d2cadd189d14f5cccd/R) as the comparison release.

## Prepare the table

Provide one TSV row per cell with a unique `cell` ID, your categorical metadata, and two precomputed coordinates for embedding views. Use the first two dimensions of the same `UMAP_ki67Corrected` reduction for the three views. The command does not run UMAP or correct Ki-67. Use `--x` and `--y` to select alternate coordinate columns. Bar plots need only the ID and two categorical fields. Keep complete observations and use consistent IDs. A literal `NA` is a category. Missing or padded fields are rejected. Keep patient-level identifiers and outputs private.

```tsv
cell	Group	Location	celltype_level2	Patient.ID	UMAP1	UMAP2
c1	A	Cortex	Tcell	P1	1.0	2.3
c2	B	Cortex	Bcell	P2	-1.1	0.4
c3	A	Medulla	Tcell	P1	0.5	1.7
```

```sh
java -jar omicsmatic.jar ditto-seq embedding --input cells.tsv --label celltype_level2 --out phenotypes
java -jar omicsmatic.jar ditto-seq embedding --input cells.tsv --label Patient.ID --seed 121 --opacity 0.3 --out patients
java -jar omicsmatic.jar ditto-seq embedding --input cells.tsv --label Location --seed 121 --opacity 0.3 --out locations
java -jar omicsmatic.jar ditto-seq bars --input cells.tsv --label Group --group Location --out by-location
java -jar omicsmatic.jar ditto-seq bars --input cells.tsv --label Location --group Group --out by-group
```

- `embedding.svg` and `points.tsv` use input order unless `--seed` requests the R 4.x Mersenne-Twister rejection sampler without replacement. The example seed is a reproducible choice. Default diameter is 0.2 mm and default opacity is 1.
- `bars.tsv` includes every observed label crossed with every observed group, including zero counts. The upstream `percent` field is the cell count divided by the group's total, from 0 to 1. The SVG stacks those fractions unless `--scale count` selects counts. The unit of analysis is a cell. Donors with more cells contribute more.
- `colors.tsv` records the assigned colors. Both views accept `--palette colors.tsv` with `label` and `hex` columns, one `#RRGGBB` value per label. Supply a matching named palette for each study color vector. Without one, the first 40 dittoSeq colors repeat. Sorting uses Java string order. R factor levels and locale can change order.

**SKIP3** means the input or palette is unavailable. Restore the file. **FAIL2** means to check headers, identifiers, values or palette coverage. Inspect `WARNINGS.md`, correct the problem and retry with a fresh directory.

## Validation

R is needed only for comparison. From the pinned release above, place the raw files `utils-getters.R`, `utils-data-edit.R`, `dittoBarPlot.R`, `DittoDimPlot.R`, `DittoScatterPlot.R` and `dittoColors.R` together in `source`. The [verifier](ditto-seq/verify.py) checks their hashes. The [R reference](ditto-seq/reference.R) uses the unchanged data-gathering functions and the original draw-order conditional with a minimal cell-name container, supplied metadata vectors and a stored matrix.

```sh
python -B docs/literature/ditto-seq/verify.py --java java --jar omicsmatic.jar --source source --rscript Rscript --work new-check --receipt comparisons.json
```

The synthetic comparison checks all 576 point records across three views, both directional bar tables with 18 combinations and four zeros, the heights of count and fraction stacks, and all 40 colors. The SVG layout is independent. The comparison does not verify ggplot2 pixel parity, the study's cell-level table or the historical random draws.

## Palette attribution

The hexadecimal palette comes from [dittoColors.R](https://github.com/dtm2451/dittoSeq/blob/7727ea80a10d9c20e0ed43d2cadd189d14f5cccd/R/dittoColors.R). Its [license](https://github.com/dtm2451/dittoSeq/blob/7727ea80a10d9c20e0ed43d2cadd189d14f5cccd/LICENSE) follows.

```text
MIT License

Copyright (c) 2019 Daniel Gary Bunis and The Regents of the University of
California

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
