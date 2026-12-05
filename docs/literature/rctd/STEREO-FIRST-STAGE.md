# First-stage RCTD on the P117 adrenal Stereo-seq atlas

The authors assigned each segmented cell to one of four parent groups before fitting the narrower adrenal lineages in additional RCTD runs. This comparison uses the first-stage doublet model on three independently sampled sections. [P117 article](https://doi.org/10.1038/s41588-026-02737-1) · [Archived author notebooks](https://doi.org/10.5281/zenodo.20258071)

## Cells and coordinates

We selected 250 cells per donor from the publicly released annotated atlas. All 225,177 atlas cells met the authors’ requirement of more than 100 UMIs. Within each section we ranked identifiers by SHA-256 of the fixed salt `P117-RCTD-first-stage-v1`, donor label and cell identifier, separated by NUL bytes. The 250 lowest hashes entered the fit in their original atlas order. Published annotations and expression profiles played no part in ranking. The authors’ original first-stage notebooks used 309,808 cells before downstream annotation. The released annotated atlas represents a different sampling population. [Selection and count recovery](../../../tools/literature/rctd/stereo_inputs.py) · [Count audit](ADRENAL-STEREO-COUNTS.json)

| Public donor | Original section | Annotated atlas cells | Cells in the original notebook fit | Selected | Selected with at least 300 UMIs |
| --- | --- | ---: | ---: | ---: | ---: |
| Female, 20 years | A02996D4 | 85,276 | 135,356 | 250 | 214 |
| Male, 13 years | D02170D2 | 64,499 | 80,096 | 250 | 160 |
| Male, 40 years | C01939E6 | 75,402 | 94,356 | 250 | 29 |

We recovered integer counts from the published log expression using the cell UMI totals. Each selected cell passed independent checks of the number of detected genes, integer rounding, forward transformation and total UMIs. The spatial objects use the original `(x,y)` coordinates decoded from each packed cell ID. The female atlas displays those coordinates directly. The male displays use `(y,20000−x)` at age 13 and `(y,25000−x)` at age 40. For the 40-year donor, the earlier full-atlas comparison with the separate GEO cell-bin file verified every entry at 20,830 shared gene symbols. [Count and coordinate audit](ADRENAL-STEREO-COUNTS.json)

## Reference and model

**The reconstructed reference changes the biological comparison.** The GEO integer counts matched the 60,146 public reference-cell identifiers. For every cell, the GEO total exceeded the processed atlas total by 3 to 14,305 UMIs. The authors also used a smaller high-resolution reference. Their preparation notebook rebuilt focused cortex and mesenchyme annotations, excluded selected low-quality groups, removed cells present in two source objects and retained genes with a unique updated HGNC symbol. The published four-parent counts below come from the authors’ hierarchy notebook. [Public reference audit](ADRENAL-INPUTS.md) · [High-resolution reference preparation](https://gitlab.com/api/v4/projects/70440345/repository/files/Adrenal2%2FStereoSeq%2FHighResolutionReference.Rmd/raw?ref=37c1dd5ff83d04663b8266f0cddba2c45becd445) · [Hierarchy source](ADRENAL-SOURCE.json)

| Reference parent, in original factor order | Authors’ notebook | Reconstructed GEO reference |
| --- | ---: | ---: |
| AdrenoMesen | 38,254 | 40,076 |
| Medulla | 917 | 1,121 |
| Endothelium | 8,021 | 9,865 |
| Immune | 8,213 | 9,084 |
| **Total** | **55,405** | **60,146** |

We mapped adrenocortical cells, pericytes and VSMCs to AdrenoMesen. Chromaffin cells and SCPs formed Medulla. B cells, T/NK cells, macrophages and neutrophils formed Immune. Endothelium retained its published label. The original spacexr 2.2.1 `Reference` constructor used `n_max_cells=100000` and retained all 60,146 reconstructed cells. The independent original R and packaged fits use identical S4 reference and spatial objects, seed 117, one core and the original doublet model defaults. [Fitting code](../../../tools/literature/rctd/stereo_fit.R)

## Comparison criteria

The software comparison matches every fitted cell in order across all four raw weights, both doublet weights and the complete original classification table, including rejected spots. It checks categorical fields exactly and numerical fields at a prespecified absolute tolerance of 10⁻⁸. The biological comparison uses fitted singlets with a published final annotation that maps unambiguously to one parent. It records doublets, rejects, filtered cells and missing labels separately. The final atlas annotations incorporate subsequent hierarchical fits. These comparisons evaluate only the first-stage call. Individual-cell outputs remain on the authorized Linux host. [Comparison code](../../../tools/literature/rctd/stereo_run.py)

**Runtime warning.** The original female-20 fit reported separate sparse-to-dense allocations of 10.9, 2.7 and 2.5 GiB for the full reference. Allow enough memory for simultaneous reference matrices even when testing 250 spatial cells. The public command preserves the original warnings and rejected classifications in its output directory. Review those classifications before interpreting weights.

## First-stage donor results

The original and packaged runs produced byte-identical raw weight tables, two-type weight tables and complete classification tables in every section. Across 750 cells this comparison covers 3,000 raw cell-type weights, 1,500 doublet weights and all nine classification fields. All six runs completed. [Aggregate comparisons and input fingerprints](STEREO-FIRST-STAGE.json)

The original R fits retained all 750 selected cells. They classified 708 as singlets and rejected 42. Neither doublet class occurred in this selected subset. Of the 708 singlets, 683 (96.5%) matched the broad parent assigned from the published final annotation.

| Section | Fitted cells | Singlets | Rejected | Singlets matching published parent |
| --- | ---: | ---: | ---: | ---: |
| Female, 20 years | 250 | 245 | 5 | 241/245 (98.4%) |
| Male, 13 years | 250 | 237 | 13 | 227/237 (95.8%) |
| Male, 40 years | 250 | 226 | 24 | 215/226 (95.1%) |

The singlet denominators were uneven across lineages. The parent calls agreed for 508/528 published AdrenoMesen cells and 163/164 Medulla cells. There were only seven comparable Endothelium cells (six matches) and nine Immune cells (six matches). Published labels incorporate later stages of the authors’ pipeline and provide a consistency check for these reconstructed fits.

## Reproducing the comparison

Restore the public Stereo-seq H5AD and the GEO files listed in the reference manifest. Prepare the reference CSC counts and metadata with the same script used for Visium. The Python environment for count recovery needs h5py, NumPy and SciPy. The queue uses system Python 3.11 or later, Java and the original spacexr 2.2.1 Rscript. Use a new private working directory on Linux and set the paths below to your checkout, study inputs, JAR and Rscript. [Reference generations and restore commands](ADRENAL-REFERENCE-GCS.json) · [GEO count preparation](../../../tools/literature/rctd/adrenal_counts.py)

```bash
umask 077
mkdir "${work}"
cp "${repo}/tools/literature/rctd/stereo_fit.R" "${work}/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 "${scientific_python}" "${repo}/tools/literature/rctd/stereo_inputs.py" \
  "${atlas}/HumanStereoSeqAllSamples.h5ad" "${work}/inputs"
nice -n 10 "${rscript}" --vanilla "${work}/stereo_fit.R" prepare "${work}" "${prepared}/reference" all
python3 -B "${repo}/tools/literature/rctd/stereo_run.py" --work "${work}" \
  --reference "${prepared}/reference" --rscript "${rscript}" --jar "${jar}" --jar-sha256 "${jar_sha256}"
```

The queue runs a single fit at a time. The per-donor comparison records all run exit codes. On failure, inspect that donor’s original log or the packaged `WARNINGS.md` before interpreting the aggregate results.

The private recovery archive preserves the 750 selected cells, the input reference, all six fitted objects and the original logs. Its manifest records the SHA-256 digest and size of each of the 71 files (799,858,889 bytes). [Private archive recovery receipt](STEREO-RESULTS-RETENTION.json)
