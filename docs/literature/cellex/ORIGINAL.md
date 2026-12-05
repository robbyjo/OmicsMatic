# CELLEX 1.2.2 reference calculations

OmicsMatic calls the released CELLEX `ESObject` and `compute` functions. The pinned installation contains the same 28 Python source files as the upstream v1.2.2 tag. P192 specifies CELLEX but leaves its version unreported. [Release source and GPLv3 license](https://github.com/perslab/CELLEX/tree/5b41b0505c734da42dc1b694b4f8aa46712ac9a8) · [Runtime and dependency versions](ORIGINAL-RUNTIME.json)

## Released mouse control

The authors supplied 27,998 genes, 1,099 cells and three cell types from a mouse brain dataset. Their regression test uses float64. We also tested the package default, float32. With default preprocessing both precisions retained 7,410 genes. The direct upstream run received the authors’ original CSV files. The OmicsMatic bridge received a Matrix Market conversion with independent gene and annotated cell axes. Every gene, cell type, and all **800,280 values** across 18 result matrices and two precisions matched. The optional summary export matched all **296,412 values** across its ten tables at both precisions. The controls compare full numeric precision and check where nonfinite values occur. [Author test](https://github.com/perslab/CELLEX/blob/5b41b0505c734da42dc1b694b4f8aa46712ac9a8/tests/test_recreate_benchmark.py) · [Comparison by table and precision](ORIGINAL-CONTROLS.json)

**The authors’ saved GES and aggregate tables differ from a fresh upstream run.** At relative tolerance `1e-10` and absolute tolerance `1e-12`, the float64 control found 291 discrepancies in the observed GES weights and three in the permuted weights. Each occurred where zero cells outside the focal type expressed the gene. CELLEX computes the outside-group mean by subtracting two totals, then adds `1e-100` to the denominator. This calculation is sensitive to floating-point evaluation when those totals are nearly equal. The original environment used to write the tables is unknown. The differences propagated to 8,212 of 22,230 ESμ values, with maximum absolute difference 0.25. DET, EP and NSI matched the frozen tables at the stated tolerance. [Original GES calculation](https://github.com/perslab/CELLEX/blob/5b41b0505c734da42dc1b694b4f8aa46712ac9a8/cellex/metrics/ges.py) · [Archived reference and restoration command](ORIGINAL-REFERENCE.json)

**Raw Java preprocessing changed specificity ranks in the development build.** It produced different default ESμ values in 7,354 cells at float32 and 8,099 at float64. Disabling normalization reduced the difference. Float32 retained 114 ESμ differences, while float64 matched every ESμ on this input. The production command runs the released preprocessing on raw inputs. All four development comparisons retain discrepancy counts for every matrix. [Development comparison](ORIGINAL-NATIVE-DIAGNOSTIC.json)

The final packaged default, hybrid and original routes matched all **2,400,840** values across six runs at both precisions. `cellex prepare` reproduced every original summary value. Given those saved summaries, `cellex score` matched **800,280** original specificity values with the Python executable unavailable. Changing a byte in a prepared table triggered exit 2, an instruction to restore the inputs, and no published scores. [Final packaged comparison](ORIGINAL-PACKAGED.json)

The sparse-input control included repeated coordinates, an explicit zero, a nonvarying gene, and deliberately disabled filtering. All 144 returned values agreed, including 56 nonfinite entries reported to the caller. Negative or nonfinite counts, duplicated gene IDs and incompatible dimensions returned exit 2 with an explanatory error. An unavailable CELLEX environment or a missing input returned exit 3 with the required action. These failures published no results. [Edge-control receipt](ORIGINAL-EDGE-CONTROLS.json)

## Runtime and replay

Use Python 3.10 with the pinned requirements for the qualified stack. The upstream implementation materializes a dense gene-by-cell matrix during preprocessing. Budget room for several full-sized arrays, and retain the selected precision in the analysis record. [Pinned requirements](../../../tools/literature/cellex/controls_requirements.txt)

```sh
python3.10 -m venv cellex-env
cellex-env/bin/python -m pip install -r tools/literature/cellex/controls_requirements.txt
cellex-env/bin/python -m pip check

gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/cellex/upstream-mouse-1.2.2/cellex-v1.2.2.tar.gz#1796451061368875' cellex-v1.2.2.tar.gz
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cellex-env/bin/python tools/literature/cellex/controls.py prepare cellex-v1.2.2.tar.gz mouse-reference
cellex-env/bin/python tools/literature/cellex/controls.py compare mouse-reference src/main/resources/org/jlinalg/omics/cellex/workflow.py mouse-comparison
cellex-env/bin/python tools/literature/cellex/controls_edges.py src/main/resources/org/jlinalg/omics/cellex/workflow.py edge-comparison
```
