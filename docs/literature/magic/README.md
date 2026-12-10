# MAGIC expression imputation

Use `magic impute` to diffuse a normalized cells-by-genes expression matrix over a cell graph. Use `impute-original` to run the reported Python package. Both commands return a cell-labelled matrix. The `violin` command joins a column from that matrix to cell annotations and writes a plot, its underlying values and per-group quartiles. [Native graph and solver details](NATIVE.md) · [Original runtime setup](ORIGINAL.md) · [Paper and comparison](PAPERS.md)

~~~sh
java -jar omicsmatic.jar magic impute --expression normalized.tsv \
  --genes genes.txt --knn 5 --t 3 --seed 0 --out imputation
java -jar omicsmatic.jar magic violin --imputed imputation/imputed.tsv \
  --metadata cells.tsv --group library --gene Ppia --out distributions
~~~

The first column of both input tables must be named `cell`. Use unique cell identifiers and gene names. Write requested genes one per line. The plot requires the same cells in both files and accepts annotations in any row order. It reports sample size, exact zero count, minimum, quartiles, median and maximum for each group. Quantiles use linear interpolation between adjacent sorted observations. Constant groups generate a warning about the plot bandwidth.

**Ties at the neighbor cutoff can change imputed expression.** In the published package example, selecting different neighbors at equal distances changed individual values by up to 0.0184. When reproducing a prior run, export its graph with `impute-original --export-graph true` and supply `--graph graph.tsv` to native `impute`. [Tie comparisons](NATIVE.md)

**SKIP3** means a prerequisite was unavailable. Read `WARNINGS.md`, restore the named file or configure the documented Python runtime, and use a fresh output directory. **FAIL2** means the command failed. Check the reported cell or gene identifiers, numeric fields, graph settings and original runtime log. Source warnings can accompany a successful run. Review them alongside the output matrix. [Runtime and diagnostics](ORIGINAL.md)
