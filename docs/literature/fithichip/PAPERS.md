# FitHiChIP in the 250-paper corpus

One mouse study used FitHiChIP to call cis interactions from Micro-C contact maps and transcription-factor ChIP-seq peaks. The 250-paper search found five mentions in the P013 article text, including nested figure captions, plus one methods citation. The methods paragraph, Figure 4c and Extended Data Figure 8i identify the workflow and the displayed loops. [Article](https://doi.org/10.1038/s41586-024-08333-9) · [Frozen source roles](SOURCE-ROLES.json)

**Upstream smoothing failure.** In the regional MEF–SOX2 peak–peak fit, the original R spline reports “smoothing parameter value too small”. The upstream shell exits successfully despite the missing fit. The adapter emits `FAIL2` with a warning and withholds the collective output. Requesting types 2, 3 and 4 individually permits separate verification of the surviving families. For a new biological analysis needing peak–peak estimates, review the depth and peak coverage and supply a broader appropriately matched input and statistical background. The comparison retains the failed request.

| Authors’ setting | Value |
|---|---|
| Contact input and peak annotation | Nextflow-produced multiresolution Cooler and MACS2 broadPeak |
| Resolution and cis distance | 1,000 bp bins, 1,000 to 2,000,000 bp |
| Foregrounds | `IntType=5` requests peak–peak, peak–nonpeak, peak–all and all–all fits |
| Background and correction | `UseP2PBackgrnd=0`, `BiasType=1` (loose background and coverage regression) |
| FDR and merging | `QVALUE=0.01`, `MergeInt=1` |

## What the public records contain

GSE201852 lists 45 coverage tracks, five multiresolution Micro-C files and one raw archive with 12 MNase coverage tracks. The authors’ two GitLab repositories contain 72 and 86 entries. Their nucleosome-array repository supplies genuine 48-hour OCT4, SOX2 and KLF4 broadPeak tracks and a merged OSKM interval file. The examined releases leave the historical FitHiChIP revision, the precise peak file assigned to each plotted condition, and the published scored loop tables unresolved. Exact historical loop-track replay would require those assets and the original genome-wide modeling inputs. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201852) · [Peak source](https://git.ecdf.ed.ac.uk/soufi_lab/motif_nucleosome_arrays/-/tree/d92ddfe98a2a8c8b1adf55956ef4d4d85349614b) · [Source audit](STUDY-SOURCES.json)

We extracted all measured within-region contacts from the deposited MEF and mESC 1-kb matrices on mm9 chr6, interval [118,500,000, 126,500,000). This 8-Mb window surrounds the Nanog region in Figure 4c. The two squares contain 366,898 and 523,116 nonzero pixels, representing 1,552,773 and 1,681,110 contacts. Of these pixels, 348,365 and 492,434 lie within the configured distance range. The reference includes four peak masks, with 366 OCT4, 524 SOX2, 435 KLF4 and 742 combined intervals. Applying each 48-hour mask to both contact maps holds the mask constant for the software comparison. The 8-Mb boundary changes the coverage estimates and statistical background relative to a full mouse genome. [Reference members and restore instructions](STUDY-REFERENCES.json)

## Published figure and measured maps

Figure 4c labels the early map MEFs and the final map iPSCs/ESCs. Each published heatmap matched its corresponding deposited map more closely. For 24,453 pixel pairs at 99 separations, mean within-separation Spearman correlation was 0.264 with MEF and 0.157 with mESC in the early panel. The final panel gave 0.311 with mESC and 0.149 with MEF. Rotating the raw counts within each separation gave correlations from −0.036 to −0.025. Four arrowheads were localized graphically. Their coordinates carry figure-resolution uncertainty, and the printed loop-score track supplies no machine-readable historical q-values. [Figure extraction and correlations](STUDY-FIGURE.json)

## Regional fits and figure arrows

Seven of the eight map/mask combinations produced every requested foreground. Three foregrounds succeeded for MEF with the SOX2 mask. The 31 valid fits returned 5,105,661 finite interaction tests, 15,000 significant contacts and 11,034 merged entries. These totals include the same contact in multiple foregrounds or mask runs. Inside the Figure 4c window the corresponding counts were 154,430, 1,051 and 752. With the OCT4 peak–peak model, the MEF and mESC panels had seven and six merged entries in this window, including four identical anchor pairs. [Per-foreground counts](STUDY-CALLS.tsv) · [Cross-state overlap](STUDY-OVERLAP.tsv)

Across all 62 arrow-by-foreground comparisons, 55 contained a tested contact within 5 kb on each anchor axis of a graphical arrow tip. None contained a significant or merged loop within that distance. The published loop-track coordinates and q-values remain unresolved. The record includes all nearest-pair distances, coordinates, counts and q-values. [Arrow comparisons](STUDY-DIRECT.json)

Native Java rescored every fitted expected count and made the same FDR decision on all 5,105,661 tests. Maximum absolute differences in p and q were 1.80 × 10⁻¹⁴ and 9.23 × 10⁻¹⁴. Merging the original q-values and merging the native q-values each recovered the 11,034 ordered source representatives, cluster spans, counts and connectedness values. [Final native comparisons](STUDY-NATIVE-FINAL.json) · [Exact native comparison driver](https://github.com/robbyjo/OmicsMatic/blob/4c9cd20c62e1fb5f414871265f0177aa8c68feaf/tools/literature/fithichip/study_compare.py)

The packaged original matched the independently launched original on all 93 fitted, thresholded and merged tables. Ninety were byte-identical. The three remaining tables came from the mESC–SOX2 peak–nonpeak fit. Its 99,479 tests, 20 significant contacts and 19 merged loops had identical coordinates, order and FDR decisions. The largest differences were 3.13 × 10⁻¹³ in expected count, 1.20 × 10⁻¹⁴ in p and 7.40 × 10⁻¹⁴ in q. The final and preceding executables produced identical scientific and failure records. [Final original comparison](STUDY-PACKAGE-FINAL.json) · [Release comparison](STUDY-RELEASES.json)

## Run the regional comparison

Restore the panel and supply the authentic source checkout, its tool directory, its R package library, a built OmicsMatic JAR and an empty working directory. The April 2024 FitHiChIP revision handles Cooler's multiresolution selector. The paper leaves the actual software revision unspecified. Use Python 3.11 or newer with NumPy and pandas for table verification. Recreating the input extraction also needs requests, h5py and cooler. Recreating the figure check also needs SciPy and PyMuPDF. [Publication-era source](https://github.com/ay-lab/FitHiChIP/tree/0ea1ac21be870908c672316ffbb630189dc6fae2)

```bash
# Set REPO, JAR, SOURCE, TOOLBIN and RLIB to absolute installed paths.
# Run in an empty writable directory.
set -eu
: "${REPO:?}" "${JAR:?}" "${SOURCE:?}" "${TOOLBIN:?}" "${RLIB:?}"
D="$REPO/tools/literature/fithichip"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/fithichip/p013-nanog-8mb-v1/panel.zip#1796879377185425' panel.zip
echo 'bbffd422963f293ddb1c7f705618ec7f7cc7eb4b3c94c7f1cfbbfc0f43a6df17  panel.zip' | sha256sum -c -
python3 -m zipfile -e panel.zip panel
python3 "$D/study_original.py" --source "$SOURCE" --bin "$TOOLBIN" --r-library "$RLIB" \
  --panel "$PWD/panel" --out "$PWD/direct" --peaks OCT4 SOX2 KLF4 combined
python3 "$D/study_package.py" --jar "$JAR" --source "$SOURCE" --bin-dir "$TOOLBIN" --r-library "$RLIB" \
  --panel "$PWD/panel" --out "$PWD/packaged"
python3 "$D/study_compare.py" packaged --jar "$JAR" --direct direct --packaged packaged --out STUDY-PACKAGE.json
python3 "$D/study_compare.py" native --jar "$JAR" --direct direct --out native
python3 "$D/study_results.py" --direct direct --figure "$REPO/docs/literature/fithichip/STUDY-FIGURE.json" --out science
```
