# DoubletDetection 4.2 on one human RNA library

[Hwang et al., Nature, R045](https://doi.org/10.1038/s41586-025-09083-y) report DoubletDetection for snRNA-seq and multiome RNA in the human brain. Both their [RNA filtering script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/filter_cells_genes_doublets.py#L76-L104) and [multiome RNA script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/Multiome/multiome_rna_dd.py#L50-L72) remove Scrublet positives before fitting DoubletDetection. The adapter follows the two scripts that specify PhenoGraph. [Another example](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/scrublet_and_DD.py#L31) uses `use_phenograph`, which the 4.2 constructor does not accept.

## Warnings and required actions

- **Prepare one library at a time.** Supply prefiltered RNA counts after upstream QC and Scrublet. Preserve row and feature order. The command skips upstream QC, chromatin assays, merging, annotation and biological interpretation. Use metadata from the same library when filtering downstream matrices.
- **Exit 3 (SKIP3)** means a prerequisite is unavailable. Restore the input or install the pinned Python environment where permitted. If installation is prohibited, skip this analysis.
- **Exit 2 (FAIL2)** means invalid inputs, provider failure, timeout or a numerical discrepancy. Correct the indicated cause. Check stderr, `WARNINGS.md` and `analysis-status.json`. Retry in a fresh output location.
- **Exit 0 can include warnings.** Check `versions.tsv`, `engine.log` and the manifest. A seed alone cannot reproduce stochastic Louvain assignments. Keep `partitions.tsv` to reproduce the scores. Review partial votes and missing labels before using `retained.tsv`.

## Fit

Use an isolated Python 3.11 environment. [DoubletDetection 4.2 on PyPI](https://pypi.org/project/doubletdetection/4.2/) and [PhenoGraph 1.5.7](https://pypi.org/project/PhenoGraph/1.5.7/) are required. Install the original wheel with compatible dependencies. The tested pins are in [requirements.txt](doubletdetection/requirements.txt). The adapter checks the installed core module's SHA-256 and the availability of the bundled Louvain binaries. It limits numerical libraries and PhenoGraph's separate process pool for cluster ordering to one worker.

```sh
python -m pip install -r docs/literature/doubletdetection/requirements.txt
java -jar omicsmatic-0.4.1.jar doubletdetection fit --counts counts.tsv --python /path/to/python --out result
```

Use a UTF-8 TSV with columns `cell`, `gene`, `count`. Each row gives one nonzero matrix entry. Group rows by cell. Provide positive integer counts up to 2,147,483,647. Omit zero entries and avoid duplicate cell–gene pairs. Features and cells are indexed by first occurrence. Use at least 25 cells and 30 observed genes for the augmented graph and PCA. This minimum checks dimensions only. Standard scaling may require substantial memory even for sparse data.

| Setting | Default | Interpretation |
| --- | --- | --- |
| `--iterations` | 25 | Study setting. Use 2–1000 iterations to enable voting. |
| `--p` | 1e-16 | Per-iteration upper-tail threshold, inclusive. |
| `--voter` | 0.3 | Minimum fraction of valid votes to call a doublet, inclusive. |
| `--seed` | 0 | Passes the 4.2 default. Zero leaves NumPy parent draws unseeded. Use a positive integer for a seeded parent draw stream. |
| `--timeout` | 86400 | Provider time limit in seconds. |

As in both filtering scripts, the classifier uses standard scaling and PhenoGraph. The other 4.2 defaults include 30 PCs, up to 10,000 variable genes, a synthetic fraction of 0.25 relative to input cell count and parent sampling without replacement. Java validates every log probability, score, voting fraction and label against the live fit. Numerical comparisons allow absolute error up to 1e−9 times the larger of one and the reference magnitude. Labels must agree.

## Native Java rescoring

```sh
java -jar omicsmatic-0.4.1.jar doubletdetection score --partitions result/partitions.tsv --out replay
```

This operation needs only Java. It also accepts `--p` and `--voter`. The input columns are `cell`, `kind`, then consecutive `iter1`, `iter2`, and so on. Each observed cell occupies one `observed` row. Each `synthetic` row is a slot reused across iterations, whose parents may change. Row IDs must be unique within each kind. Community IDs are nonnegative integers or −1 for unassigned. Keep all assignments, including synthetic cells and outliers.

For each community, the Java code counts synthetic members and uses the strict hypergeometric probability of seeing **more** than that many in a draw of the community size. The full observed and synthetic populations include outliers. This matches the provider's `logsf(k)`. Unassigned cells have NaN log probability. Both NaN and negative infinity are masked before voting and calculating the negative mean natural log probability.

- `logp.tsv` gives per-cell natural log tails in iteration order.
- `calls.tsv` includes valid iterations, positive votes, voting fraction, doublet score and label. Label 1 flags doublets. All-masked cells have NA scores and labels.
- `retained.tsv` contains only observed cells with label 0, matching the scripts' explicit filter. This preserves the supplied cell order.

## Verification

```sh
python -I -B -X utf8 docs/literature/doubletdetection/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --work fresh-check --receipt comparison.json
```

The [verifier](doubletdetection/verify.py) calls the real classifier on 400 artificial cells and 75 features. It independently recomputes SciPy hypergeometric tails from the returned stochastic partitions and passes those tails to the original 4.2 voting and scoring methods. Two threshold profiles check native labels, scores, exclusions and exact replay. Missing Python and an unsupported one-iteration configuration exercise the two nonzero exits. The default quick check uses three iterations. Supply `--iterations 25` for the study settings. The checks establish numerical behavior on synthetic data only.
