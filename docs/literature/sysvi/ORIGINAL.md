# SysVI training and embedding

SysVI integrates normalized single-cell expression across systems such as studies or technologies. Its conditional variational autoencoder uses the selected system as the batch affected by the cycle-consistency loss. Additional categorical or continuous covariates condition the network. OmicsMatic runs the installed `scvi.external.SysVI` implementation and exports its posterior mean per cell. The H5AD commands were tested with scvi-tools 1.3.0, AnnData 0.11.4 and CPU PyTorch 2.6.0. The P062 paper names the SysVI tutorial and leaves its scvi-tools release unspecified. [Versioned upstream documentation](https://docs.scvi-tools.org/en/1.3.0/api/reference/scvi.external.SysVI.html) · [P062 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668712/)

## Input and installation

Give one uniquely named cell per row and one uniquely named gene per column. Supply the normalized gene-expression matrix in `X` or with `--layer`. To use an existing boolean highly-variable-gene mask, add `--hvg-key highly_variable`. The original cell and selected gene orders are retained. The command accepts signed Pearson residuals. Raw count normalization, gene selection and the study's cell QC precede training. The existing `scvi-tools` request-file workflow also supports SysVI with matrix files, metadata and explicit training recipes. [Matrix workflow](../../../examples/scvi-workflow/README.md)

Supply the Python interpreter with `--python` or set `SYSVI_PYTHON`. On Linux x86-64 with Python 3.12, the project's checked CPU lock reproduces the qualified stack. In a clean environment, run the following commands from the repository root.

```sh
python3.12 -m venv sysvi-env
sysvi-env/bin/python -m pip install --no-deps --require-hashes -r examples/scvi-workflow/bootstrap-requirements.txt
sysvi-env/bin/python -m pip install --no-deps --require-hashes -r examples/scvi-workflow/requirements-cpu.txt
sysvi-env/bin/python -c "import scvi; from scvi.external import SysVI; print(scvi.__version__)"
```

The CPU lock uses the original wheel URLs and hashes. Some Linux systems require the distribution's `python3.12-venv` package. An existing compatible interpreter can be supplied directly. GPU training requires a compatible CUDA-enabled PyTorch installation and `--accelerator gpu`. The tested package uses CPU by default. Scanpy and Scrublet are needed when reproducing the separate P062 preprocessing. [CPU lock](../../../examples/scvi-workflow/requirements-cpu.txt)

## Fit a model

```sh
java -jar omicsmatic.jar sysvi fit --input normalized.h5ad --batch-key study \
  --categorical-covariates sex --continuous-covariates age \
  --hvg-key highly_variable --epochs 200 --seed 0 --threads 1 \
  --python sysvi-env/bin/python --out fit-results
```

Choose the system and covariates from the study design. Specify comma-separated observation column names when using multiple covariates. Set `--layer residuals` if that is where the prepared expression is stored. The available controls include architecture, prior, split, validation frequency, batch size, accelerator, threads and cycle-loss weight. The 1.3.0 defaults used here include a 15-dimensional latent space, two 256-unit hidden layers, dropout 0.1, a five-component VampPrior and cycle weight 2. The fit command defaults to 200 epochs, seed 0, a 90% training split and validation every epoch. The model reports the effective partition sizes and the saved history. A short fit exercises the implementation and needs its own convergence assessment.

The 1.3.0 upstream constructor draws default VampPrior cell indices using the **number of genes** as its upper bound. For matrices with more genes than cells, this can select a nonexistent row. Use `--pseudoinput-indices 0,1,2,3,4` for an explicit five-component initialization when all five indices exist. Indices refer to the input's zero-based cell order. A standard normal prior uses `--prior standard_normal`. Random initialization and explicit cell choices can lead to different fits. [Pinned upstream constructor](https://github.com/scverse/scvi-tools/blob/1.3.0/src/scvi/external/sysvi/_model.py)

Read `latent.tsv` for the cells and posterior-mean coordinates, `history.tsv` for the training and validation series, and `run.json` for configuration, library versions, dimensions and split counts. The `model` directory contains the original upstream checkpoint, the selected `features.tsv` and its setup description. OmicsMatic also exports `encoder.h5` when the trained encoder can be represented by the native reader. If that export reports a warning, the original fitted model and embedding remain available.

## Apply a fitted model

```sh
java -jar omicsmatic.jar sysvi embed --input normalized-query.h5ad \
  --reference normalized.h5ad --model fit-results/model \
  --python sysvi-env/bin/python --out query-results
```

Use a trusted checkpoint from this workflow and its matching scvi-tools version. The query may reorder the training genes or include additional genes. Every training feature and registered metadata key must be available. The reference H5AD is the original fitting cohort in its original row order. Supply it for different query cells so upstream model initialization has the original categories and VampPrior rows. For the original fitting cohort itself, `--reference` is optional. The fitted category mappings govern inference on query cells. `sysvi encode` can apply the exported posterior-mean encoder in Java. [Native inference](NATIVE.md)

**Warnings and recovery.** Exit 3 indicates a missing input file, incomplete model directory, missing Python runtime, incompatible saved-model version or unavailable requested device. Restore the named dependency and rerun in a new output directory. Exit 2 indicates an invalid matrix, option, covariate mapping or failed upstream computation. Read `WARNINGS.md` and `sysvi.log`; correct the reported cause before retrying. The original Python logs include framework warnings and the original exception. The failed attempt retains its status and log. Completed training records the original loss history for convergence review.

The packaged CLI was compared with an independent call to scvi-tools 1.3.0 on a synthetic signed-expression control with two systems, sex and age. Training and checkpoint restoration each agreed on all 192 posterior-mean coordinates to within 4.93 × 10⁻¹⁰. A 14-cell query with different cell IDs and reversed gene order agreed on all 42 coordinates to within 4.31 × 10⁻¹⁰. All six negative controls returned their expected failures or skips and produced no latent table. [Aggregate comparison](ORIGINAL-VALIDATION.json) · [Reproducible control](../../../tools/literature/sysvi_runtime_validate.py)
