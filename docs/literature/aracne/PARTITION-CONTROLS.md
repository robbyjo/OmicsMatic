# ARACNe-AP calibration and pruning controls

We tested how network size changes with the number of samples and with the mutual-information (MI) cutoff. The inputs are generated rank matrices with known block structure, independently permuted ranks, and a three-variable Gaussian chain. These tests can be run without human data. The [pancreatic study comparison](PAPERS.md) and [B-cell comparison](ORIGINAL.md) cover measured expression.

| Samples | Original fitted cutoff, nominal P = 10⁻⁸ | Java empirical 99th percentile, nats | Held-out null pairs above the Java cutoff |
|---:|---:|---:|---:|
| 128 | 0.194579 | 0.045546 | 8 / 512 |
| 256 | 0.109434 | 0.022828 | 8 / 512 |
| 512 | 0.060060 | 0.009921 | 6 / 512 |

For the Java column, we used the 99th percentile of 512 independent permutations at each sample size and counted strict exceedances on a second set of 512. The original 2016-04-01 ARACNe-AP fitted its own threshold at the paper's nominal P = 10⁻⁸. Across the three sizes, none of the 3,072 permuted pairs passed that threshold. This number of permutations measures observable false positives at these sample sizes and cannot resolve a probability of 10⁻⁸. [Original results](PARTITION-ORIGINAL.json) · [Native results](PARTITION-NATIVE.json)

**Known partition scores.** For each sample size we constructed pairs with one, two, four or eight occupied diagonal rank blocks. Each block has equal probability and is balanced across its four subquadrants. The expected adaptive-partition scores in nats are 0, ln(2), ln(4) and ln(8). Java matched all 12 expectations. The original engine retained the three positive pairs at each size and matched their expected scores within 4.45 × 10⁻¹⁶. The independent pair was below each fitted cutoff. [Partition generator](../../../tools/literature/aracne/partition_controls.py)

**Indirect association.** We simulated 1,024 observations in the chain X → M → Y with an adjacent population correlation of 0.85. The two adjacent population MI values were 0.641 nats and the indirect value was 0.369. Java estimated 0.391, 0.361 and 0.214 nats for X–M, M–Y and X–Y, respectively. At a zero cutoff, DPI removed X–Y and retained both adjacent edges. These estimates preserve the ordering used by DPI and fall below the population values in this example. [Native results](PARTITION-NATIVE.json)

## Reproduce the controls

Supply a new scratch directory for each command. The scripts print their summaries to standard output. The original comparison requires your authorized, private 2016-04-01 SourceForge JAR and a Java 8 launcher. The OmicsMatic JAR runs with Java 17 or later.

```sh
python3 -B tools/literature/aracne/partition_controls.py \
  --jar /path/to/omicsmatic.jar --scratch /path/to/new-native-controls
python3 -B tools/literature/aracne/partition_original.py \
  --original-jar /private/path/to/Aracne.jar --java8 /path/to/java8/bin/java \
  --scratch /path/to/new-original-controls
```
