# CellHint harmonization for two human single-cell studies

[R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) integrated an external limb-bud study with nuclear profiles using scVI. The authors used `cellhint.harmonize()` and `cellhint.treeplot()` to reconcile cell-type annotations and checked the results against marker expression. The article does not specify a CellHint version or every argument. This implementation uses the original [1.0.0 release](https://pypi.org/project/cellhint/1.0.0/) and its [alignment defaults](https://cellhint.readthedocs.io/en/latest/cellhint.harmonize.html) on a supplied joint latent representation.

## Inputs and commands

Provide a headered TSV with `cell`, `dataset`, `label`, then one or more numeric dimensions. Each row represents a unique cell. Use the same coordinates, in the same order, from a single joint embedding for both datasets. Exclude unrelated numeric metadata. For scVI use the latent dimensions before UMAP. The command assumes that cells have passed QC and that each study has labels. It does not remap reads, fit scVI, discover markers or independently validate the proposed alignment.

```tsv
cell	dataset	label	latent1	latent2
N001	Nuclei	Group A	-1.1	0.2
N002	Nuclei	Group B	1.1	-0.3
L001	Limb	Early	-1.0	0.3
L002	Limb	Late	1.0	-0.2
```

Identifiers are strings. A literal `NA` or a zero-padded ID is preserved. Require unique headers, finite coordinates and exactly two datasets. Avoid control characters, surrounding spaces, coordinate name `count`, and CellHint's special tokens. Dataset and label fields cannot contain `_____`, `CXCXCXCX`, `=`, `∋` or `∈`, or be named `NONE`, `UNRESOLVED` or `UNASSIGNED`. Reserve `relation` and `__relation` for output columns.

```sh
java -jar omicsmatic.jar cellhint prepare --input cells.tsv --out inspected
java -jar omicsmatic.jar cellhint harmonize --input cells.tsv --python /path/to/venv/bin/python --out aligned
```

Both commands produce `cells.tsv` with validated coordinates and `centroids.tsv` with the number of cells and coordinate means per dataset and label. Preparation is native Java. Alignment uses the validated cells, leaving CellHint to compute its internal distances and label correspondences. The adapter sets `use_rep="embedding"` to use Euclidean distances in the supplied latent space. It retains the default threshold search, normalization and cell reannotation. The plot size scales with the number of relationships.

- Read `relation.tsv` in the dataset order shown in its header. A one-to-one alignment is marked `=`. `∋` marks a label containing a counterpart and `∈` the reverse.
- `reannotation.tsv` retains each cell's original dataset and label with the proposed alignment and group. Inspect `NONE`, `UNRESOLVED` and `UNASSIGNED` explicitly.
- **Review `tree.png` and independent marker evidence before accepting labels.** The plot and proposed labels alone do not establish equivalence. Check `WARNINGS.md` and `cellhint.log`. Keep outputs private if inputs identify participants or specimens.

## Runtime and errors

Only harmonization needs Python. In a dedicated Python 3.11 environment, use that interpreter to install [requirements.txt](cellhint/requirements.txt) with `python -m pip install -r docs/literature/cellhint/requirements.txt`. Annoy may require a C++ compiler. On Windows the tested installation used Microsoft C++ build tools. Point `--python` to the environment's `python.exe`. The adapter checks the version and SHA-256 digest of the release's Python source files before analysis. It records library versions in `versions.tsv`.

**SKIP3** indicates a missing file, interpreter or unusable environment. Restore the file or install the pinned dependencies if permitted. Where installation is disallowed, leave alignment skipped. **FAIL2** indicates an invalid table, failed fit, plotting problem or inconsistent output. Inspect the diagnostic, check coordinates and IDs, then rerun in a new directory. Increase `--timeout` from 1,800 seconds if needed. Failed and skipped runs leave no analysis tables or figure.

## Validation

Use the same environment for the [comparison](cellhint/verify.py).

```sh
python -I -B -X utf8 docs/literature/cellhint/verify.py --java java --jar omicsmatic.jar --work new-comparison --receipt cellhint.json
```

The verifier builds an independent AnnData object from 96 synthetic cells and runs the released functions directly. It compares seven Java centroids, two one-to-one matches, two rows representing a split label, all cell annotations and groups, and all pixels of both tree images. It checks a missing interpreter and a duplicate cell ID. No study cohort or biological conclusion was reproduced.
