# Human LDL morphology from cryo-EM class averages

Berndsen and Cassidy measured the diameter and eccentricity of human low-density lipoprotein (LDL) class averages in MATLAB R2022a (9.12.0.2009381) with Image Processing Toolbox 11.5. Their released script thresholds individual MRC stack sections, keeps the largest connected foreground region and measures its equivalent ellipse. The native Java command implements this measurement. [P028 study, Morphological analysis](https://doi.org/10.1038/s41586-024-08467-w) · [Original MATLAB script, lines 1–35](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/blob/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391/matlab/LDL_diameterANDeccentricity.m#L1-L35)

```sh
java -jar omicsmatic.jar matlab-morphology measure \
  --input LDL_200Classes.mrc --out ldl-morphology --masks true
```

Use an extracted float32 MRC2014 stack (mode 2, standard column/row/section axis order) and a new output directory. The reader supports little- and big-endian stacks and skips the declared extended header. The default calibration is the script’s **1.916015625 Å/pixel**. Supply `--angstrom-per-pixel` for an independently calibrated stack. Density and pixel calibration are distinct quantities. [Pinned class-average archive](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/blob/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391/data/LDL_200Classes.mrc.zip) · [MRC2014 format](https://www.ccpem.ac.uk/mrc-format/mrc2014/)

## How the measurement works

Each section uses a 256-bin grayscale histogram and Otsu’s global threshold. Floating-point histogram bins cover [0,1]. Values outside this range enter the nearest endpoint bin. The raw pixel is foreground when it is strictly greater than the resulting normalized threshold. If more than one bin maximizes between-class variance, their mean index sets the threshold. The released data contain 2,306,729 pixels outside [0,1]. The command reports this in `WARNINGS.md`. [MATLAB graythresh](https://www.mathworks.com/help/images/ref/graythresh.html) · [MATLAB imbinarize](https://www.mathworks.com/help/images/ref/imbinarize.html)

Foreground pixels that touch at an edge or corner belong to the same component. The largest component by area is retained, with ties resolved by the first column-major pixel in the displayed array. The returned ellipse has the component’s normalized second moments, including the 1/12 within-pixel variance of a unit square. Centroids are one-based. Empty sections have status `EMPTY` and undefined ellipse fields. A nonfinite input intensity produces a visible failure. [MATLAB bwconncomp](https://www.mathworks.com/help/images/ref/bwconncomp.html) · [MATLAB regionprops](https://www.mathworks.com/help/images/ref/regionprops.html)

The script calls `ReadMRC` without including that reader. The default `--layout matlab-columns` treats the fast MRC coordinate as the first MATLAB subscript (image row). Use `--layout mrc-rows` to display conventional MRC rows. Transposition changes reported centroids, orientation and mask coordinates. Tied-component discovery can also change. The authors’ histograms report axis lengths and eccentricity. They provide no coordinate-oriented masks or per-image centroids for comparison. [Author’s source tree](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/tree/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391)

`measurements.tsv` reports both calibrated axes and their arithmetic mean. The authors assign their code variable `diameter` the **major axis**, but plot the **average of major and minor axes** for the diameter histogram. Use `average_diameter_angstrom` to compare with Figure 1c. Each row describes one class average. The study code weights each class once. Its separate ten-group k-means and plotting code uses these two axis lengths. This command exports the measurements for those downstream analyses. [Measurement and plotting code](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/blob/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391/matlab/LDL_diameterANDeccentricity.m#L29-L105)

## Comparison with the authors’ figure

**The deposited stack and the two published histograms contain 184 class averages.** The file is called `LDL_200Classes.mrc`, and Figure 1c’s caption says 200. Its header and 48,235,520-byte payload encode exactly 184 sections of 256 × 256 float32 pixels. We measured every section. Both histograms in the original PDF independently sum to 184. The numerical results reproduce all four study statistics at their printed precision. [Article and Figure 1c](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839476/) · [Original PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839476.1/PMC11839476.1.pdf)

| Quantity | Measured from the deposited stack | As printed |
|---|---:|---:|
| Minimum average diameter | 16.1928 nm | 16.2 nm |
| Maximum average diameter | 22.3827 nm | 22.4 nm |
| Mean average diameter | 19.2968 nm | 19.3 nm |
| Mean eccentricity | 0.477134 | 0.48 |

The checker uses the vector axis ticks in the article PDF to convert the heights of the embedded histogram bars to counts. All **13 diameter bins** (5 Å wide) and **12 eccentricity bins** (0.05 wide) match the independent measurements. The largest height residual from the nearest integer is 0.112 count. These plotted counts do not identify individual particles or their masks. [All published and measured counts](P028-figure1c-histograms.tsv)

For the software comparison, SciPy labels 8-connected components and scikit-image computes Otsu thresholds and point-pixel ellipse moments. The checker adds unit-square variance to the latter, measures each axis and eccentricity independently and compares the per-section masks, including background pixels. Each released section has a unique optimal Otsu bin. The Java output matched every one of 12,058,624 mask pixels. Across all sections, the largest absolute difference in average diameter was 7.59 × 10⁻¹² Å and the largest eccentricity difference was 1.48 × 10⁻¹³. The reference calculation uses the authors’ complete deposited image stack. **Direct MATLAB execution was skipped.** To perform that check, supply licensed MATLAB R2022a, Image Processing Toolbox 11.5 and the study’s `ReadMRC` reader, then compare the retained masks and axes section by section. [SciPy labeling](https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.label.html) · [scikit-image region properties](https://scikit-image.org/docs/stable/api/skimage.measure.html#skimage.measure.regionprops)

## Repeat the comparison

Use Python with NumPy, SciPy and scikit-image. Add PyMuPDF to check the original figure. The measured comparison used NumPy 1.24.3, SciPy 1.11.1, scikit-image 0.24.0 and PyMuPDF 1.25.5. The checker verifies the pinned stack bytes and writes independent per-section values, a package comparison and the recovered histogram counts. Omit `--input` to download the original author archive. Omit `--paper-pdf` to check only the deposited stack. [Portable checker](../../../tools/literature/ldl_morphology_check.py)

```sh
python3 tools/literature/ldl_morphology_check.py \
  --input LDL_200Classes.mrc --paper-pdf PMC11839476.1.pdf \
  --jar omicsmatic.jar --out ldl-paper-check
```

| Original | SHA-256 |
|---|---|
| Author ZIP | `0576676b521728942f70bc16bd8f69fdf14fab9344505b3a6979e8c87692af1e` |
| MRC stack | `0f5a32a94b92cc57c7a7d91a7f0ebc688ad31d7ac0d4cf3146758e6291cc04a0` |
| MATLAB script | `115f72a033a3b2ef9a8cee012bb7bc2743ff6df7afb920058c7960c57424a91b` |
| Article PDF | `8ba4b4b8cd1537eca4efe3ec88012bbf373bb60e63c66b84780e03f1fd810b18` |
