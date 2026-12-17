# ChiaSig calls and cross-run consensus

[P003, an integrated view of human chromatin contacts](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804090/) describes filtering quantitative ChIA-PET contacts by requiring agreement across runs of ChiaSig. The authors varied three settings and held the remaining controls fixed. They also used Peakachu, a separate step. The paper gives no ChiaSig version. This command uses the [original Paulsen 0.93 distribution](https://github.com/cheehongsg/ChiaSigScaled/blob/d1ff6164940e26c49affe0a78fcec2527db45da4/Paulsen-Package/ChiaSigCPPv093.zip) archived with ChiaSigScaled. The scaled rewrite has a different executable version.

## Call loops on a prepared contact table

Use one dataset per invocation. Supply seven whitespace-separated BEDPE fields without a header. Fields 1–3 are the chromosome, start and end of the first anchor. Fields 4–6 describe the second. Field 7 is the positive integer contact count. Both anchors must be on the same chromosome, ordered by increasing integer midpoint. Supply each pair once. Distinct intervals sharing a midpoint fail because the upstream ordering uses midpoint identity. Start and end must be nonnegative with start < end. Coordinate sums and doubled chromosome counts must fit signed 32-bit integers.

```sh
java -jar omicsmatic-0.4.1.jar chia-loops call --input contacts.bedpe --program PATH_TO_CHIASIG --grid paired --out NEW
```

Each run uses `-m 8000 -S 4 -s 6 -A 0.01 -a 0.1 -n 1000`. Maximum distances are 1,000,000, 2,000,000 and 4,000,000 bp. **Choose a grid explicitly.** The paper describes both count cutoffs as either two or three. It does not specify whether mixed pairs were tested.

| Grid | Refinement and final cutoffs at each distance | Required runs |
| --- | --- | ---: |
| `paired` | (2,2), (3,3) | 6 |
| `factorial` | (2,2), (2,3), (3,2), (3,3) | 12 |

The adapter uses the original program to estimate expectations, refine the model and call contacts. `--timeout` sets the per-process limit in seconds, default 3600. The original program can require substantial memory for dense chromosome matrices. Use a suitable host, with enough distinct distances for 1,000 quantiles.

## Inspect the output

- `runs.tsv` records the two reported probability cutoffs, count and output checksum for each combination. The corresponding BEDPE file and standard error log use the maximum distance, refinement and final cutoffs in their filenames.
- `support.tsv` covers the union of called pairs. It reports the original count, number of supporting runs and largest reported P among supporting runs. This last column is descriptive. It is neither an adjusted P value nor an estimate for runs that did not call the pair.
- `consensus.bedpe` contains the original counts of pairs present in **every** setting, in input order. All six coordinate fields must match. This explicit convention preserves the original anchor intervals. The authors did not publish a matching tolerance. Inspect any empty-consensus warning before proceeding.

**SKIP3** means input or the executable is missing. Restore the required file, supply the path to ChiaSig 0.93 or leave calling skipped. **FAIL2** means a validation error or failed upstream run. Check the diagnostic, counts, version and resources before retrying in a new directory. A partial grid never produces an accepted consensus. Upstream diagnostics are checked even on exit 0.

## Score individual pairs with Java

```sh
java -jar omicsmatic-0.4.1.jar chia-loops score --input fitted.tsv --out NEW
```

This independent calculation requires fitted values. Use tab-separated columns `id count left right total expected expected_left expected_right expected_total` in that order. Use unique pair IDs, nonnegative integer counts, marginal sums for the two anchors and the **undoubled** chromosome total, then their four fitted counterparts. Use a common set of contacts for this calculation. Each pair must fit both margins and their union must fit the supplied total. The upstream caller computes row sums over its matrices and can use a distance-restricted total. Keep these stages separate if the sets of contacts differ.

For observed overlap k, margins a and b and total N, the native calculation evaluates the inclusive upper tail of Fisher’s noncentral hypergeometric distribution with population 2N, a marked items and b draws. Let x be the fitted overlap floored at 10⁻²⁰, u and v the fitted margins and T the fitted total. Compute the odds as x(2T − u − v + x) / ((u − x)(v − x)), using single precision for fitted arithmetic and a lower bound of 0.1 on odds. A denominator at or below 10⁻²⁰ gives P = 1 and a warning. Java sums relative probabilities from the mode. Inspect `scores.tsv` for floored odds, degenerate denominators and underflow. Use higher precision before comparing underflows. This command does no spline fitting or FDR refinement.

## Compare against the original release

See [Paulsen et al. (2014)](https://pubmed.ncbi.nlm.nih.gov/25114054/) and [the public demo repository](https://github.com/cheehongsg/ChiaSigScaled/tree/d1ff6164940e26c49affe0a78fcec2527db45da4). Put the original archive under `SOURCE/Paulsen-Package_ChiaSigCPPv093.zip` and [K562 contact data](https://github.com/cheehongsg/ChiaSigScaled/blob/d1ff6164940e26c49affe0a78fcec2527db45da4/demo/K562Pol2.bedpe.gz) under `SOURCE/demo_K562Pol2.bedpe.gz`. The [verifier](chia-loops/verify.py) checks their hashes. Build the extracted original archive with its makefile on a suitable host. The local Windows comparison used Zig 0.13.0 with unmodified source from the original distribution. From its extracted root the equivalent compiler command is

```sh
zig c++ -std=c++14 -Wno-c++11-narrowing -O2 -I tclap-1.2.1/include CCCsig/CCCDataReader.cpp CCCsig/CCCMatrix.cpp CCCsig/Segment.cpp CCCsig/CCCStatistics.cpp CCCsig/ChiaSig.cpp spline/spline.cpp stocc/fnchyppr.cpp stocc/mersenne.cpp stocc/stoc1.cpp stocc/stoc3.cpp stocc/userintf.cpp stocc/wnchyppr.cpp -o ChiaSig.exe
```

From the project root, use Python with SciPy and NumPy.

```sh
python docs/literature/chia-loops/verify.py --source SOURCE --program CHIASIG_EXE --java JAVA_EXE --jar JAR_FILE --out NEW.json
```

On the K562 example, direct calls and the adapter agreed for all 12 settings. The paired grid gave 157 consensus pairs among 286 distinct calls. The factorial grid gave 149 among 299. Nine Java upper tails matched SciPy within 5 × 10⁻¹³ in absolute probability. The degenerate example produced the documented warning.

The comparison uses 3,126 K562 contact records from chromosomes 13, 18 and 21. It checks direct upstream results and exact anchor agreement separately from numerical tests on fitted examples. The study’s original runs and its subsequent Peakachu training, coverage filtering and loop merging remain unverified.
