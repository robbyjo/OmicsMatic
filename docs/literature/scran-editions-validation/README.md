# Qualified original scran editions

All three exact original scran editions passed independent execution qualification on Linux x86_64 with R4.4.3. The unchanged selected source and full dependency population are checked; this does not reconstruct an author's historical environment.

| Edition | Original comparisons | Intended refusals | Windows saved checks | R packages |
| --- | ---: | ---: | ---: | ---: |
| 1.28.2 | 14 | 11 | 3 | 132 |
| 1.30.2 | 14 | 11 | 3 | 132 |
| 1.34.0 | 14 | 11 | 3 | 130 |

[Actual run 46585732703](https://github.com/robbyjo/OmicsMatic/actions/runs/46585732703) used source commit `94f9ac76a93208b97de74abe4cf79e7b2797c3e0`. [QUALIFICATION.json](QUALIFICATION.json) binds all three per-edition qualifications, complete original comparison contexts, actual29-test Windows/Linux results and all49 scientific source identities. The same producing JAR was verified for every edition.

Each edition covers complete original modelGeneVar/getTopHVGs, buildSNNGraph and findMarkers results. Fixtures include all2000 genes and200 cells of the original mockSCE construction, and a separate complete2000-gene/100000-cell sparse assay. Every typed result field and available metadata curve evaluation was compared with a fresh direct original call. Patient blocking, numeric design, all three graph weights and t/Wilcoxon/binomial markers are exercised. No extra cell/gene subset or source patch is used. Legitimate empty HVG selections remain empty.

All11 refusals per edition check their declared causes. Missing runtime, input or unsupported editions skip before R execution. Invalid inputs, confounded design, whole-input/result capacity and owned wall limits retain diagnostics, leave no completed operation and leave no owned live process. Windows verifies three complete saved bundles per edition with the identical actual producing JAR and executes no R.

**Warnings and required actions:** use the [current guide](../../scran-development.md). SKIP3/exit3 means a missing, forbidden or unsupported prerequisite: skip dependent analysis and separately provide the exact permitted runtime. FAIL2/exit2 means invalid data, integrity, capacity, process or numerical failure: inspect the saved diagnostics and diagnose before a new output. Keep local WSL disabled. Never repair identifiers/nonfinite values, subset an input to force a pass, infer an author design, change an edition or refresh an old binding.

P082's historical model matrix and literal effect threshold remain unresolved. Supplying design selects the original linear-model branch; the source adds group terms itself. Normalization, PCA, Louvain/modularity, AUC scoring, cluster annotation and manual merging remain separate operations. No author dataset, whole paper, biological accuracy or whole-goal completion is claimed. Public command and catalog role admission are documented separately in the [catalog integration](../scran-catalog-validation/README.md). These historical execution records add no automatic family credit.

The [first matrix](FIRST-MATRIX-RESULT-46584527108.json) is retained separately:1.34.0 passed, while both older installs stopped before analysis for a missing dependency. The [exact dependency review](DEPENDENCY-SOURCE-REVIEW.json) and later successful run establish the correction without patching original source. The historical [single-edition1.34.0 record](../scran-workflow-validation/README.md) stays unchanged at its original commit. This new execution record supersedes the frozen setup asset's pre-run status note; saved captures retain their original notices.

[Cleanup receipt](CLEANUP-20261201.json): disposable compiler outputs, software test bundles/JARs, downloaded CI ZIPs and private build caches were removed after publication. The10 CI artifacts were retired with independent404 readback; run logs, outcomes, pinned source, original archives, current qualification records and required shared runtimes remain. Rebuild and rerun the recorded source to reproduce software tests; byte-identical GitHub ZIP recreation is not promised. For actual study results, retain the real producing JAR and original inputs as required by the adapter.
