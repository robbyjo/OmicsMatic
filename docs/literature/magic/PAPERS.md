# MAGIC in the 250-paper survey

P062 lists **magic-impute 3.0.0** in “Python packages for data analysis” and says it used MAGIC-imputed counts for violin plots in “snRNA-seq analysis.” The article identifies other data for dot plots, UMAPs and differential expression. P055 cites the diffusion method while discussing pseudocell assignment. The authors’ released code did not establish execution of the package. P150 links to the MAGIC glycemic-trait consortium. One paper contributes a MAGIC software observation. [P062 article](https://doi.org/10.1038/s41586-026-10964-z) · [250-paper evidence audit](STUDY-ROLES.json) · [P055 code snapshot](https://github.com/MacoskoLab/brain-atlas/tree/c478f73b5dc6e222275c4671e232f9ae1a6abab0)

## Comparison on the study’s public wild-type nuclei

We retained all 15,434 nuclei in GSM8850985 and all 7,783 in GSM8850986. Each library contained 32,285 input features. We normalized each nucleus to 10,000 counts using its complete library total and took the square root. The graph used 128 evenly spaced genes from the original feature order that were detected in at least 5% of both libraries, plus six prespecified housekeeping genes. Those six genes provided the comparison values. These are qualification choices. The authors’ historical plotting matrix, graph and parameter settings were unavailable. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292137) · [Reference files and restore commands](STUDY-REFERENCES.json)

| Comparison | Cells | Values | Maximum absolute difference |
| --- | ---: | ---: | ---: |
| Original Python versus packaged original, GSM8850985 | 15,434 | 92,604 | 0 |
| Original Python versus packaged original, GSM8850986 | 7,783 | 46,698 | 0 |
| Original Python versus packaged original, 512 nuclei per library | 1,024 | 6,144 | 0 |
| Original Python versus native Java, same balanced subset | 1,024 | 6,144 | 4.22 × 10⁻⁹ |

The full-library analyses used 30 principal components. The balanced comparison used normalized expression directly as graph coordinates. All fits used five neighbors, decay one, three diffusion steps and seed zero. Independently multiplying each fitted transition matrix three times reproduced every selected expression value. For both packaged routes on the balanced subset, the violin command retained all 1,024 Ppia values and cell keys. Each library’s five quantiles agreed with NumPy and its zero count matched the matrix. [Numerical results](STUDY-COMPARISON.json) · [Comparison script](../../../tools/literature/magic/study_compare.py)

To repeat the comparison, restore the six named GEO files and the pinned Python runtime. Use that Python with `study_compare.py prepare panels --sources sources`, then `oracle panels --case CASE` and `packaged panels --case CASE --jar /path/to/omicsmatic.jar` for each of `GSM8850985`, `GSM8850986` and `balanced`. Run `summarize panels --jar /path/to/omicsmatic.jar` to write the aggregate JSON. Use a fresh working directory. [Runtime](ORIGINAL.md) · [Commands and error actions](README.md)
