# Single-cell contact imputation with scHiCluster

OmicsMatic applies the scHiCluster 1.3.2 chromosome imputation procedure to raw, unbalanced contacts. It reads a fixed-resolution Cooler, one cell of a single-cell Cooler, or one resolution of a multiresolution Cooler. The Java implementation reads HDF5 directly and writes an ordinary symmetric-upper Cooler with float32 counts. [Original implementation](https://github.com/zhoujt1994/scHiCluster/blob/v1.3.2/schicluster/impute/impute_chromosome.py) · [Cooler format](https://cooler.readthedocs.io/en/latest/schema.html)

```sh
java -jar omicsmatic.jar schicluster impute \
  --input 'atlas.scool::/cells/CELL' --chromosome chr19 \
  --resolution 10000 --pad 1 --std 1 --rp 0.5 --tol 0.01 \
  --window-size 30000000 --step-size 10000000 --output-dist 5050000 --min-cutoff 0.00001 \
  --out chr19-imputed
```

Build the command from a current checkout with `./gradlew executableJar` (Windows PowerShell: `.\gradlew.bat executableJar`). The packaged JAR is under `build/cli/`. Replace the JAR path, cell and chromosome with your inputs. Use ASCII chromosome and assembly names for this Cooler writer. A plain `.cool` uses the root group. For an `.mcool`, select a group such as `atlas.mcool::/resolutions/25000`. Omit `--chromosome` to impute all chromosomes separately. When selecting one chromosome, output bin IDs start at zero and the chromosome retains its original name and genomic coordinates.

The two Nature atlases formed raw matrices from trans contacts and cis contacts with anchor separation greater than 2,500 bp. Apply this filter to contact pairs before binning if you are reconstructing their inputs. After binning, the original anchor separation cannot be recovered. The command uses cis pixels and preserves the distinction between square and symmetric-upper input storage. The studies report Gaussian convolution with pad 1, random walk with restart, whole-chromosome coverage at 100 kb, and output distances of 10.05 Mb at 25 kb and 5.05 Mb at 10 kb. Output distance controls which diagonals are retained. Window and step sizes control the portion of the matrix used to estimate each value. The example uses the 30 Mb window, 10 Mb step and minimum score of 0.00001 selected for the 10 kb reconstruction. The articles do not specify the historical window and step. [Comparative neocortex study](https://doi.org/10.1038/s41586-023-06819-6) · [Adult mouse brain atlas](https://doi.org/10.1038/s41586-023-06805-y)

### Running the analysis

The command takes the bin size from the selected group. If you supply `--resolution`, it must agree. The direct upstream function defaults to a 500 Mb window, 10 Mb step, 500 Mb output distance, pad 1, standard deviation 1, restart probability 0.5, tolerance 0.01 and minimum cutoff 0. Pad is the Gaussian truncation radius in standard deviations. Zero bypasses smoothing. Pass `--logscale` to transform raw counts with log2(1 + count). Window, step and output distance are converted to bins by integer division. A positive minimum cutoff keeps values strictly greater than the threshold. An optional chromosome selector processes one chromosome in isolation.

### Outputs and warnings

- `results/imputed.cool` contains the upper triangle of the normalized imputed matrix. Open it with `cooler.Cooler(path).matrix(balance=False)`. The output values are normalized and should be read without an additional balancing weight.
- `results/windows.tsv` records the chromosome, zero-based local start bin, window length, iteration count, final change and convergence flag. With restart probability 1 the original procedure bypasses iteration.
- `results/summary.json` records effective settings, cis input and output pixel counts, and the number of windows that reached the iteration limit. `manifest.yaml` records file hashes.
- **A warning about convergence** means at least one window reached 30 iterations before meeting tolerance. The original procedure returns its final iterate. Inspect the flagged windows before interpreting that chromosome.
- **SKIP3** means the input could not be read. Supply a readable local file and select the intended group. **FAIL2** reports a malformed group, incompatible options, invalid data or an output error. Read the terminal message and `WARNINGS.md` when created, correct the input or options, and use a fresh output directory.
- Imputation can fill in many initially empty bins. Use adequate heap and scratch space for the selected chromosome and windows. Chromosomes can be run separately. Inspect scientific settings before changing the window or step because they affect output values.

### Comparison with the original software

| Bin size | P053 motor-cortex cell, retained pixels | P061 atlas cell, retained pixels |
| --- | ---: | ---: |
| 100 kb | 136,155 | 124,080 |
| 25 kb | 383,724 | 72,543 |
| 10 kb | 738,013 | 26,910 |

All 1,481,425 stored coordinates and float32 scores matched the unmodified release exactly. All windows converged. Independent synthetic controls also tested empty chromosomes, cutoff ties, square input, alternate Cooler groups, and below-diagonal matrix queries. Published individual imputed Coolers for these two cells were unavailable in the examined deposits. [Study inputs and parameters](STUDY-METHODS.md) · [Numerical comparison](STUDY-COMPARISON.json)

The study comparisons use one named public mouse cell per paper and the complete mm10 chromosome 19 at three resolutions. Each comparison uses the same reconstructed input for Java and the upstream release. P053 additionally called cluster-level loops at 10 kb. Reproducing those calls requires its group-level analyses. P061 used the imputed matrices for downstream compartment, boundary and interaction analyses. [Study comparisons](STUDY-COMPARISON.json) · [Original-software controls](ORIGINAL-COMPARISON.json) · [Paper-specific records](SOURCE-ROLES.json)
