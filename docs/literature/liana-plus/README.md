# R046 LIANA+ checks

The [guide](../../liana-plus.md) describes the study operations and input contract. This example uses synthetic counts with human gene names from the installed provider. It verifies computational behavior only.

From an empty scratch directory, point CHECKS to this folder and JAR and JAVA to the absolute executable JAR and Java paths. Leave assertions enabled. These commands use a Unix-style virtual environment. On Windows use its Scripts directory and python.exe.

```sh
python3.11 -m venv env
PY="$PWD/env/bin/python"
"$PY" -m pip install -r "$CHECKS/requirements.txt"
"$PY" "$CHECKS/reference.py"
"$PY" "$CHECKS/verify.py" --python "$PY" --java "$JAVA" --jar "$JAR" \
  --fixture "$PWD" --work tested --receipt check.json
```

The independent direct-provider run starts with 624 cells. The normalized input must come from the count layer because the main matrix contains zeros. One donor contributes to two conditions. Eight cell types include groups over the 50-cell cap. The reference applies the study's subsampling and normalization, calls rank aggregation, pivots with pandas and runs LIANA+ NMF. The verifier checks barcodes in order and aligns interaction rows by four identifiers. It compares numeric entries with relative tolerance 1e-7 or absolute tolerance 1e-8. It also checks missing Python and duplicate interactions produce codes 3 and 2 without partial tables.

With Python 3.11.14 on Windows, 568 selected barcodes matched. All 42,746 scores across 3,886 rows, the 22 by 273 matrix, 40 reconstruction errors, 418 factor scores and 5,187 loadings matched exactly in the pilot. Rank 19 was selected on this fixture. Only about 8% of the resource entities were represented. Some NMF fits reached the 1,000-iteration limit, and candidate ranks above 22 exceed the row count. Neither rank 19 nor the fixture's interactions are study findings.

| Source | SHA-256 |
|---|---|
| [PanGIAtlas notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/2.CCC.ipynb) | `23429b9c31f83890cbaef2e35f64ceb983a49fad5df5ba8a0926d1adeb6c94f4` |
| [LIANA 1.0.4 Python wheel](https://pypi.org/project/liana/1.0.4/#files) | `6d810a84c6158d9414956f40efe5d4bd658bc7c756366d03a46308d5eb9a9d4b` |
| Bundled omni_resource.csv | `9b4880f638198725177805d1cf5777b8d2f512444613d579158f1529c196ca2a` |
