# Original Spyrrow 0.1 on the P167 demo

The packaged adapter ran the authors' original `commu.cn.call` function in CPython 3.10.5. Native Java and the original function were compared by cell-pair identifier and score-column name on the strict source graph. Each slide/specimen was analyzed independently at a distance strictly below 200 global pixels. [Original source](https://github.com/liuyunho/Spyrrow/tree/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77) · [Data and paper-mode results](P167.md)

| Measured gene panel | Cases | Neighbor pairs | Native and original score values compared | Maximum absolute difference |
|---|---:|---:|---:|---:|
| 950 common genes, all released slide/specimen units | 88 | 34,624 | 78,942,720 | 0 |
| Each slide's complete 1,000-gene panel, one representative per slide | 6 | 2,131 | 5,177,414 | 0 |

The six full-panel representatives use the lower median deposited non-self edge count on each slide, with case index as a deterministic tie breaker. All six used the final paper-mode-capable JAR on its default source graph. Their original outputs also matched all 4,858,680 comparable archived values exactly. Those cells were selected for runtime verification. [Numerical report](P167-ORIGINAL.json)

**Original module warning.** The pinned upstream file defines the callable function and then runs an appended unrelated script that raises an undefined-variable error. An ordinary import fails. Use the packaged original adapter with `--python` and its documented environment. Its warning records execution of the function object already defined by the unchanged source. It also records the interpreter and hash seed. [Source definition and appended script](https://github.com/liuyunho/Spyrrow/blob/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/spyrrow/commu/cn.py)

**Panel coverage warning.** The common panel skips 3,300 database rows that lack an exact measured gene name. Use the actual slide's full expression panel to recover the article's per-gene totals. Use the native `--graph p167` option to include self-pairs and the two observed boundary edges. The paper comparison documents both the exact full-panel result and the differences on the smaller panel. [Published study comparison](P167-RESULTS.json) · [Original study archive receipt](P167-ORIGINAL-ARCHIVE.json)

After each study run, inspect the top-level `analysis-status.json` and `WARNINGS.md`. The current runner returns exit code 2 when a case fails and 3 when a case is skipped without failures. Use `run-index.tsv`, the affected `CASE/WARNINGS.md` and `CASE.log` to identify the cause. After resolving it, repeat the same parameters with `--case CASE --out NEW_DIR` to rerun just the affected case. A successful rerun returns 0. This report covers the 88 successful case outputs validated before the aggregate status enhancement. [Original result receipt](P167-ORIGINAL.json)
