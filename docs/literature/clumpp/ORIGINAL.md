# Original CLUMPP

`clumpp run-original` runs a user-supplied CLUMPP executable. The authors distribute version 1.1.2 for Linux and 1.1.2b for Windows, with a manual and two worked examples. The manual attributes copyright to Mattias Jakobsson and Noah Rosenberg. The OmicsMatic package includes the adapter. Obtain the original executable from the authors. [Official downloads](https://rosenberglab.stanford.edu/clumppDownload.html) · [Manual](https://rosenberglab.stanford.edu/software/CLUMPP_Manual.pdf) · [Method paper](https://doi.org/10.1093/bioinformatics/btm233)

```sh
java -jar omicsmatic.jar clumpp run-original --runs runs.tsv --out reference-run \
  --executable /path/to/CLUMPP --method greedy --metric g-prime --orders 1
```

Supply an ADMIXTURE Q matrix per replicate at a common K. The tab-separated manifest starts with `run` and `q`. An optional `samples` column points to the ordered sample IDs for each matrix. Without sample IDs the comparison requires exactly the same row order in every run. For CLUMPP population data, supply one positive count per Q row with `--weights`. The original parser normalizes each positive membership row to sum to one. The adapter counts rows whose sums differ from one by more than 0.02 and reports the count in the manifest and warnings.

FullSearch enumerates labelings and uses no run-order options. For Greedy and LargeKGreedy, `--orders 1` uses the manifest order. `--orders N --seed SEED` includes the manifest order and generates the remaining orders in Java. The upstream receives the chosen orders as a file. `--order-file FILE` accepts one explicit order per line using one-based run indices. `--orders all` evaluates every order. `ORDER_BY_RUN=1` orients cluster labels to the first input run.

The adapter saves the upstream `original.mean`, `original.misc`, `paramfile`, console log and any prescribed input orders. The manifest records the executable and input hashes and the original H or H′ objective. Read `permutations.tsv` for the original membership column in each aligned position. The `aligned/run-N.Q` and `consensus.Q` matrices use the normalized inputs at full precision with the original permutations. `samples.tsv`, when present, lists those output rows in run-1 order.

**Reading pairwise results.** `pairwise.tsv` preserves the four-decimal similarities printed in `original.misc`. In the authors’ weighted Arabidopsis example, the reported H′ uses a total population size of 104. The 36 printed pairwise G′ values instead agree with the weighted squared differences normalized by 95 population rows. Use the manifest objective for the overall fit. Native pairwise G′ uses the total population size. [Original comparison](ORIGINAL-VALIDATION.json)

**Warnings and recovery.** Exit 3 indicates a missing runtime or input. Install the release for your operating system, set `--executable` or `CLUMPP_EXECUTABLE`, restore any named input, and run again in a fresh output directory. Exit 2 indicates invalid input, incompatible order settings, an undefined similarity or an unsuccessful upstream run. Inspect `WARNINGS.md` and `original.log`. For a column uniformly equal to 1/K, use a whole-matrix method with G′. Increase `--timeout-seconds` or use a documented greedy search if exhaustive alignment exceeds the time available.

## Reproducing the comparison

The comparison uses both complete worked examples from the official Windows download. Arabidopsis has nine runs of 95 population rows at K=3. The chicken dataset has 100 runs of 600 individuals at K=19. The checker independently compares the original program’s rounded means to the high-precision standardized output. It compares both engines’ objectives, permutations, aligned coefficients, consensus and pairwise results. A single fixed run order makes the chicken comparison reproducible.

| Data and search | Objective from original CLUMPP | Labels checked | Pairwise values checked |
| --- | ---: | ---: | ---: |
| Arabidopsis, weighted FullSearch H′ | 0.98614839084287 | 27 | 36 |
| Arabidopsis, weighted Greedy H | 0.96901961711515 | 27 | 36 |
| Chicken, LargeKGreedy H′ | 0.65684826111975 | 1,900 | 4,950 |
| Chicken, LargeKGreedy H | 0.47057840823372 | 1,900 | 4,950 |

Across these four comparisons the engines agreed on all 2,285,130 aligned coefficients and 23,370 consensus coefficients. A direct run using each unmodified author input produced the same reported objective, permutations and pairwise table as the adapter. The chicken and Arabidopsis input tables are each evaluated twice. [Complete numerical results](ORIGINAL-VALIDATION.json)

```sh
python tools/literature/clumpp_reference.py --archive CLUMPP_Windows.1.1.2b.zip \
  --executable /path/to/CLUMPP --jar omicsmatic.jar --work new-comparison
```

Use Python 3.11 or newer and Java 21. The verifier accepts the authors’ original Windows or Linux64 executable and verifies the archive’s SHA-256 before reading the example data. [Verifier](../../../tools/literature/clumpp_reference.py)
