# Read ColabFold confidence reports

`colabfold scores` reads existing ColabFold batch output. The inputs can be an original results directory, an individual `.result.zip`, or a directory containing original per-job archives. A directory can contain several jobs. Use the exact filename prefix with `--job` to select one. An extracted result and an archive containing the same job should be supplied separately.

```sh
java -jar omicsmatic.jar colabfold scores --results results --out confidence
java -jar omicsmatic.jar colabfold scores --results receptor.result.zip --rank-by ptm --out confidence-ptm
```

### Result tables

- **models.tsv** gives the job, original filename rank, model family, model number and seed, residue count, mean pLDDT, saved pTM, ipTM and maximum PAE. It also gives the reconstructed score and an interval of plausible ranks among the models represented in the input. The original rank stays visible when an alternate metric reverses the order.
- **residues.tsv** gives the original positional pLDDT values on the 0–100 scale. Global positions and positions within each chain start at one.
- **pae-blocks.tsv** gives pair counts, mean and maximum PAE in ångströms for the full matrix and each ordered pair of chains. A row uses the **alignment chain** as the reference frame and the **evaluated chain** as the location whose error is estimated. Diagonals contribute to the within-chain means. Low PAE indicates higher confidence in the relative placement. The parser streams the matrix.
- The manifest identifies the source inputs by SHA-256. Blank scalar fields and omitted PAE blocks show which original values were unavailable. A ranked structure with a missing score JSON retains its model identity and a warning.

### Reconstructing a rank

ColabFold 1.5.5 ranks its full-precision predictions and then saves rounded values. With the release’s AlphaFold-ColabFold 2.3.6 backend, pLDDT ranking uses the masked mean pLDDT. The pTM and ipTM ranks use 100 times their respective scores. Multimer ranking uses `80 × ipTM + 20 × pTM`. All four reconstructed scores are on the same 0–100 scale. The source sorts in descending order within each job across models and seeds. A job can have fewer predictions than requested because of early stopping or an incomplete export. [ColabFold 1.5.5 batch source](https://github.com/sokrypton/ColabFold/blob/v1.5.5/colabfold/batch.py) · [Exact confidence implementation in AlphaFold-ColabFold 2.3.6](https://pypi.org/project/alphafold-colabfold/2.3.6/)

`config.json` records the effective `rank_by`. If it is missing, the program applies the upstream automatic choice using the observed chains and warns that the original batch may have had additional jobs. An unknown chain partition leaves automatic ranking unresolved for pTM-capable models. The plain AlphaFold2 and DeepFold model types always rank by pLDDT in this release. An explicit `--rank-by plddt|ptm|iptm|multimer` evaluates a particular metric on the saved data. If a score is unavailable, the report marks it accordingly. In particular, an omitted ipTM cannot be reconstructed from a PAE matrix alone.

The JSON rounds pLDDT, pTM, ipTM and the PAE entries to two decimal places. It also contains the original unrounded maximum PAE when available. Each model’s possible rank range allows half a unit in the last saved decimal and a small floating-point comparison tolerance. Models with missing scores can occupy any position. `agrees` means rounding and missing scores still leave one possible position equal to the recorded order within the supplied models. A wider interval is reported as `rounding_or_missing_ambiguous`. `different` identifies a recorded order incompatible with the selected score. The complete model list and seed identities are needed to compare absolute positions across an original job.

### Chain boundaries

The original `.a3m` header stores comma-separated unique chain lengths, a tab, and matching copy counts. For instance, `#45,37<TAB>2,1` expands to three ordered chains of lengths 45, 45 and 37. The command also reads chain order and counts from ranked original PDB C-alpha records. When both sources are available they must agree. Without either source, the global residue and whole-matrix summaries remain available. The command rejects conflicting rank/model identities, malformed score matrices, inconsistent axes and files that change during the read.

### Controls and scope

The independent deposited controls contain five original ColabFold 1.5.1 predictions each for four mutation-free human protein chains: AXIN1 (1DK8 A), moesin (1EF1 D), MEF2A (1EGW B) and retinoic acid receptor gamma (1FCZ A). The archived files retain their original job names, score JSONs, coordinate files, ranking logs and recorded software version. A version warning identifies this compatibility comparison. Independent 1.5.5 controls include an unmodified human apoB100 fragment, JAG1 DSL, and JAG1 DSL with NOTCH2 EGF12. The two-model complex run also uses observed mouse and rat orthologs in its supplied alignment. These small offline inference controls and their confidence values are distinct from the P232 authors’ template-assisted complex and historical reported scores. [Published ColabFold results](https://doi.org/10.5281/zenodo.16813679) · [Recovery manifest](NATIVE-SCORES-REFERENCES.json) · [Full numerical comparison](NATIVE-SCORES-COMPARISON.json)
