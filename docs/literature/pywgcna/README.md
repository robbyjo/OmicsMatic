# PyWGCNA coexpression analysis

OmicsMatic provides two commands for a sample-by-gene expression table. Use `pywgcna modules` to discover coexpression modules and summarize each module across samples. Use `pywgcna network` when you have prepared expression and a chosen soft-threshold power and need the gene-by-gene matrices.

```sh
java -jar omicsmatic.jar pywgcna modules --expression expression.tsv.gz \
  --python /path/to/env/bin/python --out discovery
java -jar omicsmatic.jar pywgcna network --expression prepared.tsv.gz \
  --power 4 --network-type "signed hybrid" --tom-type signed --tom-denom min \
  --out network
```

Both commands accept plain or gzipped UTF-8 TSV with a first column named `sample`, followed by uniquely named gene columns. Sample identifiers must also be unique. Use a new directory for each run. The module command requires the original MIT-licensed PyWGCNA 2.2.1 and its dependencies. The native network command runs in Java. [Module settings, installation and outputs](MODULES.md) · [Upstream release](https://pypi.org/project/PyWGCNA/2.2.1/)

## Interpreting the native network

The native command calculates Pearson correlations across samples, applies the selected network transformation and raises each resulting value to the supplied finite, nonnegative power. Unsigned networks use the absolute correlation, signed networks use half of one plus the correlation, and signed hybrid networks keep the positive part. The fixed-power command defaults to unsigned, the default of the upstream adjacency function. The module workflow defaults to signed hybrid. Specify the network type when comparing the two.

| Output | Interpretation |
| --- | --- |
| `adjacency.tsv` | Gene-by-gene edge weights before the original topological overlap routine changes the diagonal and undefined edges. Both axes follow the input gene order. |
| `connectivity.tsv` | Sum of off-diagonal edge weights per gene after replacing undefined edges with zero. |
| `tom.tsv` | Topological overlap based on shared neighbors and direct edge weight. The denominator uses the smaller or the mean of the two genes’ connectivities. Diagonal values equal one. |

**Warnings and recovery.** A constant or nonfinite gene can have undefined correlations. Check `WARNINGS.md` and the gene’s input column. The adjacency table preserves the power transformation on undefined correlations, including the upstream zero-power behavior. Topological overlap uses zero for undefined edges. Dense adjacency and overlap require memory proportional to the square of the number of genes. On a memory failure, increase the JVM heap with `-Xmx` or select and document a smaller gene panel. For module discovery, exit 3 means a required input or runtime was unavailable. Install the pinned environment and retry with a fresh output path. Exit 2 indicates an input or model failure. Read `WARNINGS.md` and the original model log before changing settings. [Module diagnostics](MODULES.md)

## What was verified

| Comparison | Result |
| --- | --- |
| Native network against unmodified PyWGCNA 2.2.1 | Across 48 control runs, all 491,376 adjacency entries and all 491,376 overlap entries agreed within 5.11 × 10⁻¹⁵ and 2.89 × 10⁻¹⁵, respectively. Undefined-value positions agreed. |
| Native network on six-mouse study expression | All 262,144 entries of each 512-gene matrix were compared. Maximum absolute differences were 1.35 × 10⁻¹⁴ for adjacency and 1.07 × 10⁻¹⁴ for overlap. |
| Original module discovery through the packaged command | Across a control, the authors’ tutorial panel and the six-mouse panel, gene assignments, signed eigengenes and soft-power statistics matched independent original runs exactly. |

The six-mouse panel contains 128 nuclei from each of six discovery mice and 512 genes selected from deposited counts. PyWGCNA returned two modules, containing 440 and 72 genes. The paper reported ten excitatory-neuron modules. The authors’ exact cell and gene membership and network settings are unavailable. Those differences limit inference about the paper’s particular modules. The published PyWGCNA 2.2.1 dependency requires NumPy 2.1.0 or later. Validation used NumPy 2.1.3, while the paper lists 2.0.2. [Study data and selection](PAPERS.md) · [Original runtime and comparisons](DIRECT.md) · [Native numerical results](NATIVE-VALIDATION.json) · [Packaged command checks](LOCAL-VALIDATION.json)

The study’s selected inputs, fitted module readouts and network tables were archived with verified full readback. The public receipts give member counts, sizes and checksums. [Study input](P062-STUDY.json) · [Fitted module tables](DIRECT-STUDY-ARCHIVE.json) · [Network tables](P062-NETWORK-ARCHIVE.json)

A second study fitted separate blood RNA and plasma protein networks with PyWGCNA 1.20.3. Its processed public deposit allowed an independent correlation comparison for 2,202 gene–protein pairs from 998 matched donors. The historical network inputs and module assignments remain unavailable. [Blood-study analysis and discrepancies](P157.md)
