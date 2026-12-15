# Original decoupler comparisons

The reference runs used the unmodified PyPI wheels for decoupler 1.4.0 and 1.5.0. Both used Python 3.12.3, NumPy 1.26.4, pandas 2.2.3, SciPy 1.11.4, numba 0.59.1 and anndata 0.10.8. The authors' exact dependency environments are unknown. [Release 1.4.0](https://pypi.org/project/decoupler/1.4.0/) · [Release 1.5.0](https://pypi.org/project/decoupler/1.5.0/)

## Pseudobulk

`upstream_oracle.py` constructs 11 labelled cells, four samples, three groups and six input features. It runs 33 cases per release. Numeric, membership and reporting checks compare the native sum operation on the selected matrix with the corresponding original result. Separate original controls exercise the mean and median aggregation modes. For the layer and raw controls, the native input is the exported matrix chosen by the original. Repeated runs with CSR, CSC and dense input test the source reference across storage modes.

- Both releases sort genes, then enumerate groups in sorted order and samples within each group. The base fixture retains seven of twelve possible sample–group profiles and five genes. The pseudobulk matrix defaults to float32. Nonzero proportions and the per-profile cell and count QC arrays use float64.
- The minimum numbers of cells and counts each have an effective lower bound of one. A value equal to either threshold passes. The sum-mode integer check tests the matrix grand total. Fractional observations can therefore pass when their total is an integer.
- With checks skipped, version 1.4.0 uses the signed profile total for its count threshold. Version 1.5.0 uses the absolute total. Both retain the signed total in the QC output.
- The per-group proportion filter clips the requested minimum number of samples to the number of surviving profiles in that group. A group with zero surviving profiles therefore contributes all surviving genes to the union. Applying the grouped filter to an empty union produces an AnnData index error when the original result is materialized. The sample-only control can produce a valid four-sample, zero-gene result.
- An all-zero profile or all-zero output feature is removed before proportion filtering. A sample that survives the count filter can remain when the final sample-only prevalence filter removes every gene.

Run `upstream_oracle.py <new-reference-directory>` once in each original environment. Name the two directories `expanded-1.4.0` and `expanded-1.5.0`. The comparison helper takes their common parent.

```text
python verify_pseudobulk.py --java /path/to/java --jar /path/to/omicsmatic.jar --references /path/to/references --output /path/to/new-comparison --oracle upstream_oracle.py
```

## ULM and MLM

`activity_oracle.py <new-directory>` runs both original 1.5.0 methods on a constructed matrix of four observations and eight targets with a signed network. The retained results contain three observations and two sources. Original preprocessing drops one all-zero observation, and the overlap/minimum-target rule removes the undersized source. The example includes a target missing from the matrix and retains observation identifiers with leading zeros and literal `NA`.

An independent least-squares fit uses an intercept and the surviving expression features. It fits each source separately for ULM and both sources together for MLM. The largest absolute differences across the six scores were 5.51 × 10⁻⁸ for ULM and 1.33 × 10⁻⁶ for MLM. The corresponding p-value differences were 3.83 × 10⁻⁸ and 5.74 × 10⁻⁷. The numerical comparisons use constructed inputs. The R046 tissue analyses use distinct matrices and priors, as described in the study qualification.

The packaged activity worker imports the installed original 1.5.0 methods. Use `--target-col interaction` for ligand–receptor networks named like the authors' MLM input. It records the installed package versions, diagnostics and output dimensions in `runtime.json`. Both score and p-value tables retain upstream nonfinite results. A constant observation can produce undefined ULM inference.

The final package matched all 2,588 original count/proportion values, 290 QC profiles, 494 memberships and ten expected errors across 62 native sum comparisons. Both activity methods reproduced every original estimate and p-value byte for byte. Ten packaged activity runs also covered a constant observation, two singular or saturated designs, invalid input, target filtering, dependency skips and timeout. The full saturated-design message reached the CLI warnings file. The activity comparison is reproducible with the following command.

```text
python verify_activity.py --java /path/to/java --jar /path/to/omicsmatic.jar --reference /path/to/activity-oracle-output --python /path/to/decoupler-1.5.0/bin/python --other-python /path/to/decoupler-1.4.0/bin/python --output /path/to/new-activity-replay
```

The immutable wheel copies and source-module checksums are in the feature recovery receipt `UPSTREAM-WHEELS-RESTORE.json`. Each wheel contains its original license.
