# Principal components from a GCTA relationship matrix

For per-marker or regional LD from a genotype panel, use the [native GCTA LD workflow](gcta-ld-score.md).

Use `gcta-tools` with `model: PCA` and `engine: native` for principal component analysis of one prepared genetic relationship matrix (GRM). The Java path requires no GCTA installation. [GCTA 1.94.1 source](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/grm.cpp#L669-L697) and [PCA documentation](https://yanglab.westlake.edu.cn/software/gcta/static/gcta_doc_latest.pdf#page=94)

**Check the GRM, sample order and population before fitting.** Reassigning a row to the wrong person can yield an apparently valid eigensystem. Verify marker selection, relatedness exclusions, allele frequencies and missing-data conventions when constructing the GRM. The PCA command takes the matrix as supplied.

## Fit and verify

Save the following JSON as `pca.json`. Relative paths are resolved from the request directory. For your own data describe how the GRM was prepared, change the two paths and choose a new output directory.

```json
{
  "schema_version": 1,
  "mode": "RUN",
  "profile": "GCTA-1.94.1",
  "engine": "native",
  "model": "PCA",
  "grms": [
    {
      "values": "matrix.grm.bin",
      "ids": "matrix.grm.id"
    }
  ],
  "pca_components": 2,
  "preparation_note": "Three synthetic samples in GRM order",
  "out": "fit"
}
```

* `matrix.grm.id` contains two whitespace-separated columns per sample, family ID followed by individual ID, with no header. The pair must be unique. Keep exactly the GRM order.
* `matrix.grm.bin` contains the row-wise lower triangle including the diagonal. Use little-endian IEEE float32. A matrix with n samples must contain exactly n(n+1)/2 finite values.
* A `counts` path is optional. If present, it is captured and checked for the same dimensions and strictly positive integer-valued float32 counts. The PCA calculation ignores counts. Use the binary values and IDs from a completed GRM analysis.
* `pca_components` defaults to 20. Both engines return at most n columns. If the request exceeds n, read the warning and check `requested_components` and `components` in `model-objects.json`.

To try the example in an empty directory, create the two small input files with Python.

```python
from pathlib import Path
from struct import pack

Path("matrix.grm.id").write_bytes(b"F1 S1\nF2 S1\nF2 S2\n")
Path("matrix.grm.bin").write_bytes(pack("<6f", 1, .5, 1, 0, 0, 1))
```

Run the analysis and verify its saved files. Set `JAR` to the executable OmicsMatic JAR.

```sh
java -jar "$JAR" gcta-tools --request pca.json
java -jar "$JAR" gcta-tools --verify fit
```

The example yields eigenvalues 1.5, 1 and 0.5. The first component gives equal weight to the first two samples. The second is the third sample's axis. The two people called S1 belong to different families.

## Interpret the files

Read `analysis-status.json`, `WARNINGS.md` and `model-objects.json` first. Use only admitted results. The two headerless exports under `worker/` are `result.eigenval`, the complete descending signed spectrum, and `result.eigenvec`, family and individual IDs followed by unit eigenvector coordinates for the leading components. Coordinates are unscaled by the eigenvalues.

The native solver uses the lower triangle directly in the bundled Java LAPACK DSYEV implementation. It performs no additional centering, weighting, diagonal adjustment or clipping. The Java export preserves double precision. Original GCTA prints six significant digits. Native verification refits the captured matrix and compares both exports, including the unselected eigenvalues. Both engines check eigenpair residuals and orthogonality. Original verification checks the captured files and diagnostics without rerunning an external program. A file inventory cannot authenticate a coordinated replacement.

**Compare subspaces when eigenvalues tie.** Eigenvector signs are arbitrary. Individual columns within a tied block may rotate. If `split_eigenspace` is true, request the entire block before comparing subspaces. The native boundary diagnostic compares the gap against 64 times n machine spacings at the maximum absolute eigenvalue. Review the gap and the data precision as well. A nearby but distinct component can be sensitive to input rounding.

**Review negative eigenvalues.** The native report counts all negative values including numerical noise. Inspect their magnitude and the original GRM, especially with pairwise missing observations. Do not interpret a negative eigenvalue as a positive variance fraction.

**SKIP3** means a required input, original runtime or edition is unavailable. Restore the named input or supply a verified GCTA 1.94.1 executable for `engine: original` using the `runtime` field. If installation is unavailable, skip that analysis. Native requests reject a runtime field. No automatic engine substitution occurs.

**FAIL2** means the analysis produced no complete result. Check sample identities, matrix dimensions, nonfinite entries, capacity limits and verification diagnostics. Use a new directory for each retry. Dense fitting requires n² cells and uses n³ as the work estimate. Defaults allow 5,000,000 native cells, 2,000,000 sample pairs and 2,000,000,000 work units. The output also needs space for n × k coordinates. Increase the relevant JSON limits and heap only after checking the available resources. For wide exports check `maximum_line_bytes` as well.

## Study boundaries and reproducibility

[P171](https://doi.org/10.1038/s41588-026-02678-9) and [P248](https://doi.org/10.1038/s41588-026-02682-z) used GCTA 1.94.1 for PCA. [P159](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525179/) calculated 20 components with 1.93.0. [R016](https://doi.org/10.1038/s41588-026-02640-9) projected new individuals using 1.93.2. The present checks cover the prepared-matrix calculation in 1.94.1. They leave those historical editions, original study matrices and out-of-sample projection unverified.

The [verification report](gcta-pca/RESULTS.json) covers 35 synthetic fits, 1,286 eigenvalues and 423 returned components. The [comparison script](../../tools/literature/gcta_pca/compare.py) runs the official Windows executable and Java on 29 stored GRMs and six additional matrices. It compares ordered composite sample IDs, every eigenvalue and the projections of Java vectors onto the corresponding GCTA eigenspaces. The split-tie case uses the complete original basis. The four earlier capture checks reuse one synthetic 192-sample matrix and include archived Windows and Linux outputs.

To repeat the checks, use Python 3.11 or later, the executable JAR and the pinned [official Windows package](https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-Win-x86_64.zip). Put its OpenMP library next to the executable as `libomp.dll`. The script checks the executable, library and two repository fixtures before use. Run from the repository root with an unused output directory.

```sh
python tools/literature/gcta_pca/compare.py --jar "$JAR" --gcta "$GCTA" --out pca-checks
```
