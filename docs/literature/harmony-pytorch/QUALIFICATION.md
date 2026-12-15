# Harmony-PyTorch qualification

## Where the papers used it

The healthy gut atlas (R046) integrated 1,246,039 cells across 30 principal components using `donorID_unified`. Its saved Harmony-PyTorch 0.1.7 notebook reports convergence in five rounds. The saved benchmark lists a total score of 0.588185. [Study](https://doi.org/10.1038/s41586-024-07571-1) · [Integration notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/1_QC_and_integration/2_Integration_benchmarking/02_Harmony_run.ipynb)

The popV study (P093) documents Harmony-PyTorch 0.1.7 as an optional expert for assigning reference cell labels. The reported eight-method lung and thymus consensus omits this expert. [Paper](https://doi.org/10.1038/s41588-024-01993-3) · [Historical expert implementation](https://github.com/YosefLab/popV/blob/47b42f52e303d97e9bf16ba19787851cf44e1dc5/popv/algorithms/_harmony.py#L59-L98)

## Numerical controls

Across seven synthetic inputs and five combinations of Harmony-PyTorch and scikit-learn versions, the Java implementation matched all original outer iteration counts and convergence flags. The largest absolute difference across 14,515 corrected coordinates was 0.00000313. The native guide gives the dependency versions, initialization profiles and test cases. [Numerical controls](NATIVE-COMPARISON.md) · [Runtime and test commands](RUNTIME.md)

Use the original CPU runtime for historical numerical reproduction. The Java profiles reproduce two scikit-learn first-center sampling rules. Historical scikit-learn 0.24.2 also has solver and restart differences, including behavior on ties. Replaying the full gut atlas requires its pre-integration embedding and donor labels in the corresponding row order.

## Reference-label probabilities

The pinned CPU expert calls `predict` and `predict_proba` separately. Its approximate-neighbor transformer can return different candidates on the second call. To reproduce both outputs, supply the graph captured during each call. The source categories determine how tied votes resolve. [Command guide](../../harmony-pytorch.md) · [Expert comparison script](compare_expert.py)
