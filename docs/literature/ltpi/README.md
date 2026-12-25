# LTPI phenotype construction for GWAS

LTPI estimates a research phenotype from correlated health records. The original binary fit estimates a liability for each observed pattern of binary traits. A quantitative fit combines those estimates with additional measurements from the same person. The auxiliary trait selection algorithm (ATSA) chooses traits from a genetic covariance matrix. P147 used LTPI phenotypes as input to REGENIE for nine disease GWAS. [Methods and code availability](https://doi.org/10.1038/s41588-025-02370-4) · [Historical release 1.0](https://doi.org/10.5281/zenodo.14531633)

| Command | Inputs and output |
| --- | --- |
| [`ltpi covariance`](covariance.md) | Build genetic and environmental matrices in Java from LDSC reports. Review pair coverage and eigenvalues before scoring. |
| [`ltpi binary`](binary.md) | Native single-trait Monte Carlo or two-pass GHK with a reproducible seed. Writes a binary output pair for `ltpi quantitative`. |
| `ltpi binary-original` | Binary traits, prevalences and genetic covariance. Writes scores and a configuration summary for the next fit. |
| `ltpi quantitative` | Native Java refinement of binary liabilities with quantitative traits and labelled covariance. |
| `ltpi quantitative-original` | Quantitative refinement through the authors’ Python release. |
| `ltpi select` and `ltpi select-original` | Choose auxiliary traits for a target and report their contributions using Java or the original release. |
| `ltpi rank-int` | Apply the release’s standalone inverse-normal transform to one numeric column with stochastic or averaged ties. |

For the authors’ example, run these commands from a directory containing the released `example/` folder. These commands use Java. [Original runtime setup for the optional Python adapters](ORIGINAL.md)

~~~sh
java -jar omicsmatic.jar ltpi binary --seed 143 --bin example/binput.txt \
  --prevalence example/prevalence.txt --gencov example/genetic_covariance_bin.txt --out binary
java -jar omicsmatic.jar ltpi quantitative --con example/qinput.txt \
  --gencov example/genetic_covariance_con.txt --bout binary/result --out quantitative
java -jar omicsmatic.jar ltpi select --gencov example/genetic_covariance_bin.txt \
  --pi trait_C --out auxiliary-traits
java -jar omicsmatic.jar ltpi rank-int --input example/qinput.txt \
  --column trait_D --ties average --out transformed
~~~

The standalone rank utility keeps input row order and excludes missing values from the ranks. Its default assigns tied values ordinal ranks after a NumPy-compatible permutation with seed 123. `--ties average` gives tied observations the same score. A nondefault plotting-position constant can give infinite scores at the bounds of the normal distribution. The fitted model’s `--rint` option follows that model’s own scoring code. The final executable matched all 8,054 row comparisons across 24 input and tie-mode checks to within 1.34 × 10⁻¹⁵. [Numerical results](RANK-QUALIFICATION.json) · [Rank comparison script](../../../tools/literature/ltpi/check_rank.py)

**Repeated covariance eigenvalues can change the quantitative result.** If Java warns about repeated eigenvalues within a connected covariance block, use `ltpi quantitative-original` to compare with the authors’ release. Java uses an orthogonal eigensystem for symmetric covariance. The original numerical routine can reconstruct a different covariance in this case. [Native checks](NATIVE.md)

**The published binary shrinkage code can fail.** The original Python program references an unimported covariance function in the tested shrinkage branch. The adapter reports FAIL2 and preserves the upstream error. Use the unshrunk fit where scientifically appropriate. [Original diagnostics](ORIGINAL.md)

**SKIP3** means a required input or the original runtime is unavailable. Restore the path named in `WARNINGS.md`, configure the published runtime if required, and retry in a fresh directory. **FAIL2** means parsing, model fitting or validation failed. Check the reported sample identifier, trait order, target, covariance and parameters. Record the seed and Monte Carlo sample count with every binary fit. [Native behavior](NATIVE.md) · [Study evidence](PAPERS.md)
