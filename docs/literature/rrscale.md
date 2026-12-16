# P040 marker transformation and rrscale

[P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) attributes its imaging mass cytometry transformation to rrscale 1.0. The [released notebook](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/R/01_Processing_and_QC.Rmd#L174) uses an unqualified asinh call with cofactor one. Its [image summary](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/R/01_Processing_and_QC.Rmd#L424-L433) averages raw counts by sample_id before applying asinh. The [rrscale 1.0 source](https://github.com/cran/rrscale/blob/fa6868319495e268a160bfebfc33134f25f01088/R/transformations.R) exports an asinh list with a transformation and derivative. Its forward calculation agrees with the notebook at lambda one. The notebook provides no evidence of a call to that package list.

## Run the Java calculation

```sh
java -jar omicsmatic.jar rrscale asinh --input counts.tsv --images cells.tsv --out markers
java -jar omicsmatic.jar rrscale inverse --input markers/transformed.tsv --lambda 1 --out restored
java -jar omicsmatic.jar rrscale derivative --input counts.tsv --lambda 1 --out slopes
```

Supply unique marker rows with unique cell columns, keeping raw measurements on the desired scale. Use a fresh output directory.

```text
marker	001	002	003
A	2	0	3
B	-0.1	0.2	1.5
```

The optional `--images` table applies only to the forward command. Map every cell exactly once. Sample names appear in order of first occurrence in the matrix.

```text
cell	sample_id
003	X
001	X
002	Y
```

Read `transformed.tsv` for all measurements. With image assignments, inspect `images.tsv` for counts, `image-means.tsv` for group means and `image-transformed.tsv` for the transformation of those means. The calculation includes all supplied channels and cells. Apply any filtering upstream.

The package parameter lambda defaults to one. The forward transform is asinh(λy)/λ, the inverse is sinh(λy)/λ, and the derivative with respect to the input is 1/√(1 + λ²y²). Lambda zero yields the identity and a derivative of one. Lambda and a cytometry cofactor have different meanings. Keep lambda at one for the released P040 calculations.

**Warnings.** Review `WARNINGS.md` for the source distinction, infinities, missing values and overflow. The matrix supports literal NA, NaN, Inf and -Inf. No cell is omitted when averaging. The derivative at zero lambda returns one even for missing inputs. **SKIP3** means restore the missing input or mapping. **FAIL2** means check the TSV layout, identifiers, finite lambda and input values. Correct the issue and retry in a new directory.

## Validation

Use Python 3.11 or later and base R. Download the pinned [transformations.R](https://raw.githubusercontent.com/cran/rrscale/fa6868319495e268a160bfebfc33134f25f01088/R/transformations.R). Preserve the file bytes for the SHA-256 check.

```sh
python rrscale/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --source transformations.R --work verification --receipt verification.json
```

The verifier compares synthetic measurements and raw image means against base R, plus all three package operations at lambda 0, 1, -0.5 and 3. It checks marker and cell order, signed inputs, small and large values, nonfinite results and failure handling. The checks cover arithmetic and grouping. They do not reproduce the study's imaging or cohort results.
