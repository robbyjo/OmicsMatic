# SysVI posterior means in Java

`sysvi encode` embeds cells with the encoder exported by a completed SysVI fit. Its output is the mean of the cell’s approximate posterior distribution in the trained latent coordinate system. Cells from the training set and new cells with known systems and covariate levels use the same model.

```sh
java -jar omicsmatic.jar sysvi encode --input normalized.h5ad --model fit/encoder.h5 --out java-latent
```

Supply a fresh output directory. Use the same normalization as training and supply the registered expression layer. Models trained on `X` read `X`. Models trained on a named layer read that layer. Dense, CSR and CSC AnnData matrices are supported, including signed Pearson residuals. Input `var_names` and `obs_names` must each be unique. Java selects the trained features by name and restores their order. Additional query genes are ignored. The saved training categories determine all one-hot codes and learned categorical embeddings. Registering a system, categorical level or new training feature requires a compatible model.

The Java command applies the trained affine transformations, evaluation-time batch normalization, per-cell layer normalization, covariate injection, activations and the final mean projection. Fitting the variational model and its cycle-consistency objective uses `sysvi fit` with the original scvi-tools runtime. The fitted prior and decoder affect the learned parameters during training. Posterior sampling, uncertainty, expression reconstruction and new training runs require the original model.

A successful run writes `latent.tsv` in input-cell order, with columns `cell`, `latent_1` and subsequent latent dimensions. The run report records SHA-256 hashes of the encoder and input, cell and gene counts, the registered input location and covariates. The original `sysvi embed` command can independently compute means from the saved upstream model. To compare the two outputs on the same cells, run the following command from the checkout.

```sh
python tools/literature/sysvi_encoder_compare.py upstream/latent.tsv java-latent/latent.tsv --atol 0.0001 --output comparison.json
```

The comparison requires identical ordered cell identifiers and dimensions. It reports the maximum absolute error, root mean squared error and count of coordinates outside tolerance. Small differences can arise from floating-point arithmetic.

## Comparison with trained encoders

Two independent scvi-tools 1.3.0 models were fitted for three epochs on 72 artificial expression profiles each. Each model scored 24 held-out cells across three systems, with two continuous covariates and two categorical covariates. One network used learned category embeddings, batch and layer normalization, ELU, and conditioning at all three hidden layers. The other used one-hot encoding, layer normalization, LeakyReLU and conditioning at the first hidden layer. The query reversed the training feature order and category codes, and stored signed residuals in a named layer with a distinct `X` matrix.

Java evaluated the same held-out cells in dense, CSR and CSC H5AD form. All 192 distinct cell-by-coordinate values agreed with PyTorch within 2.09 × 10⁻⁷ in every layout. These controlled inputs test the implementation. The P062 study and public pancreas tutorial provide separate biological applications. [Numerical checks and hashes](NATIVE-CONTROLS.json) · [Training and comparison script](../../../tools/literature/sysvi_native_controls.py)

## Warnings and recovery

- **SKIP3** means a required H5AD or trained encoder is unavailable. Supply the file named in `WARNINGS.md`. If the original fit skipped native export because the network uses an unsupported operation, run `sysvi embed` with the saved upstream model.
- **FAIL2** means the model, input or output location failed validation. Check the reported gene, category, matrix shape, normalization layer or nonfinite input. Retry in a fresh directory. Scoring an unseen batch category requires a model trained for that category.

The export schema follows the pinned SysVI network and its shared fully connected layers. [SysVI 1.3.0 model and module](https://github.com/scverse/scvi-tools/tree/1.3.0/src/scvi/external/sysvi) · [scvi-tools 1.3.0 layer implementation](https://github.com/scverse/scvi-tools/blob/1.3.0/src/scvi/nn/_base_components.py)
