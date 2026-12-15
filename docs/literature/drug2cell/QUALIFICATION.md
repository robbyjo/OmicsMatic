# Drug2Cell qualification

The 250-paper catalog includes three studies that used Drug2Cell. The skeletal atlas reports using curated human target sets. The gut atlas scored custom signatures on epithelial expression. Its released notebook explicitly selects the active matrix. The reproductive tract atlas describes calculating a mean over the target genes in each cell. The cited Methods and available dependency records do not establish an exact installed edition for any of these studies. [Skeletal atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) · [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1) · [Reproductive tract atlas](https://doi.org/10.1038/s41586-025-09875-2)

## Native comparison

Independent NumPy and SciPy controls cover dense, CSR and CSC expression, both input precisions, missing or repeated features, tied control bins, shared controls, nonfinite values and cancellation. The 210 synthetic comparisons cover 10,920 scores. The largest finite discrepancy in the independent matrix comparison was below 0.000000001. The native guide and runnable comparison script specify the exact test inputs. [Native comparisons](NATIVE-COMPARISON.md) · [Scoring oracle](compare_native.py)

The Java reader preserves the selected AnnData gene axis and stored matrix precision. CSC column reductions and dense reductions can produce different floating-point values. For Seurat control scoring, even small differences in gene means can change which genes share a bin. Record the matrix storage, dtype, seed and target-library edition when comparing scores.

## Original runtime

The adapter accepts a separately installed and permitted Python runtime. Its checks cover command dispatch, input conversion, target-table ordering, missing software and diagnostics. **Original numerical scoring was skipped in this qualification.** Supply your own permitted installation to run the included comparison. The synthetic native matrix checks are independent NumPy and SciPy calculations. The repository distributes the Java implementation, adapter and synthetic tests. [Runtime setup and scope](RUNTIME.md) · [Package license](https://github.com/Teichlab/drug2cell/blob/main/LICENSE)
