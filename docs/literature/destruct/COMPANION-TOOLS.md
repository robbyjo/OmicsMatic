# Software used with the P011 DeStruct calls

The P011 authors used six Python packages directly to select, compare and plot structural variants from human COLO320DM cells. Their deposited `make_figures.py` identifies the tested versions. DeStruct supplied the joint breakpoint calls. The script joins the supporting reads and cells and assigns predictions to experimental conditions. [Nature article](https://doi.org/10.1038/s41586-026-11048-8) · [Author code and data](https://doi.org/10.5281/zenodo.21725678)

| Package | Tested version | Use in the released analysis | Script lines |
| --- | --- | --- | --- |
| pandas | 2.1.4 | Keeps the first row for each read comment, counts reads and distinct cells by library and prediction, joins condition labels, and selects condition-specific events. | 165–193, 245–265 |
| NumPy | 1.26.4 | Orders the two breakend coordinates, combines their amplicon flags, and calculates the absolute span for events on one chromosome. | 104–105, 146–162 |
| PyRanges | 0.0.129 | Intersects intrachromosomal variant spans with the released hg19 TA-repeat intervals. The authors sum the overlapping bases per prediction. A separate Python loop measures fragile-region overlap. | 79–85, 100–117, 208–216, 276–295 |
| statannotations | 0.7.2 | Applies Mann–Whitney tests to comparisons of deletion overlap and variant lengths and marks the figures with significance stars. | 354–358, 482–486, 522–526, 544–548 |
| seaborn | 0.13.2 | Plots deletion overlap and event lengths and counts, duplication counts, and TA-repeat lengths. | 345–352, 369–378, 433, 473–489 |
| Matplotlib | 3.9.4 | Positions panels and genomic interval markers, draws the hatched legend, and exports the plots as SVG and the duplication panel as PDF. | 30–42, 379–390, 425–447 |

The authors list SciPy 1.13.1 in the tested environment. Their call to statannotations selects SciPy’s two-sided `mannwhitneyu` through that package. Python 3.9.19 runs the script, tqdm displays progress, and pypalettes supplies colors. [statannotations test dispatch](https://github.com/trevismd/statannotations/blob/77747db44ee9a1d2cb211da008e4fc1589c4bbff/statannotations/stats/StatTest.py#L99-L101)

The frozen paper-text extraction has 3,078 tool-use rows across 250 papers, including 15 for P011. All six observations above come from the companion code. Only seaborn has a named entry in that inventory, with six other papers and the project-wide status `native-subset-validated`. These observations add zero implementation credits. The structured record gives the inventory revision, each source span and its checksum, the archive generation, and the script SHA-256. [Structured observations](COMPANION-TOOLS.json)
