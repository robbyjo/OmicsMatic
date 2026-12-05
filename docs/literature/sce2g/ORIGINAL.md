# Original scE2G v1.3 scoring

`sce2g score-original` runs the authors’ application functions on an existing table of observed candidate-pair features. It uses the released Multiome or scATAC power-law model, the model’s six ordered predictors and its calibration table. Each invocation verifies the original Python module and the selected model files against fixed SHA-256 digests before importing the module or loading its pickle. [Source module](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/scripts/model_application/run_e2g_cv.py) · [Release](https://doi.org/10.5281/zenodo.18320555)

## Runtime

The qualified runtime used CPython 3.8.20, NumPy 1.21.6, pandas 1.5.3, SciPy 1.10.1, Click 8.1.8, scikit-learn 1.2.1, joblib 1.4.2 and threadpoolctl 3.5.0. The authors’ environment specifies the scikit-learn version used by the released pickles. The setup utility installs that wheel and seven verified source or model files in a private prefix. It can reuse an existing Python 3.8 environment with the four numerical/CLI dependencies. [Original environment](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/envs/sc_e2g.yml) · [Setup utility](../../../tools/literature/sce2g/setup_original.py)

From the project checkout on Linux x86-64, select an existing Python 3.8 base or create a private one.

~~~sh
python3.8 -m venv "$HOME/.local/opt/omicsmatic/sce2g-base"
BASE="$HOME/.local/opt/omicsmatic/sce2g-base/bin/python"
"$BASE" -m pip install 'numpy==1.21.6' 'pandas==1.5.3' 'scipy==1.10.1' 'click==8.1.8' 'joblib==1.4.2' 'threadpoolctl==3.5.0'
python3 -B tools/literature/sce2g/setup_original.py --base-python "$BASE"
python3 -B tools/literature/sce2g/setup_original.py --check-only
~~~

The default prefix is `~/.local/opt/omicsmatic/sce2g/1.3.0`. Its `bin/python` selects the private scikit-learn installation and its `source/` holds the original application module and the two model directories. Offline setup accepts `--wheel FILE` and `--source-cache DIR`. Use the original layout below for a local source cache or a separately restored `--reference`. The check rejects mismatched source or model bytes. [Multiome reference generations and restoration](P153-BCELL-REFERENCES.json) · [Released scATAC model](https://github.com/EngreitzLab/scE2G/tree/754ce2af985d201cf1a2e3e692aed09d233a16f1/models/scATAC_powerlaw_v3)

~~~text
source/run_e2g_cv.py
source/multiome_powerlaw_v3/{feature_table.tsv,model.pkl,qnorm_reference.tsv.gz}
source/scATAC_powerlaw_v3/{feature_table.tsv,model.pkl,qnorm_reference.tsv.gz}
~~~

## Run and recovery

~~~sh
java -jar "$JAR" sce2g score-original --model multiome --features observed.tsv.gz \
  --id-columns row_id --cell-type-column CellType --out scored
~~~

The default epsilon is 0.01. The original model consumes `log(abs(feature) + epsilon)` after replacing nonfinite or missing numeric input with zero. A finite epsilon override is permitted when this transformation yields finite inputs throughout. The original treats the Multiome TPM cutoff as 1 and the ATAC cutoff as 0 in the selected workflow. Explicit zero disables filtering. A missing TPM column retains unfiltered scores. At the cutoff the pair passes. The article gives separate call thresholds of 0.177 and 0.174 on filtered normalized scores. [Workflow rule](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/rules/sc_predictions.smk) · [Paper](https://doi.org/10.1038/s41588-026-02695-8)

Supply all rows for a cell type when evaluating its calibration. With explicit grouping the bridge runs each complete group through the authors’ code separately and returns rows in their input order. A group of one generally has an undefined normalized score. The result’s `run.json` records the effective parameters, counts of nonfinite score fields, warnings and output digest. The original Python path materializes the model features and scores in memory. The native command supports disk-backed ranking. [Command guide](WORKFLOW.md)

**SKIP3** means an input, verified model file or compatible runtime is unavailable. Read `WARNINGS.md` and `original.log`, restore the listed asset or set `--python` and `--reference`, then retry in a new output directory. When installation is unavailable, the bundled native command can apply both released models. **FAIL2** means a checksum, supplied feature, grouping field or analysis setting failed validation. Inspect the named failure before using any output. The original source qualification uses neutral numerical input, both model releases and the unchanged upstream command. [Comparison program](../../../tools/literature/sce2g/compare_original.py)

The separately released P153 GWAS workflow starts from supplied score tables and evaluates variant overlap and credible-set linking. Its study handover lists the original parameters and independent controls. [GWAS benchmark and replay limits](GWAS-BENCHMARK.md)
