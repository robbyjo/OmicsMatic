# HyPhy BUSTED and the P017 family screen

Use `hyphy screen` to check published dN/dS values, `hyphy summarize` to read a completed all-branch fit, or `hyphy busted` to fit one family. Only `busted` requires the external HyPhy runtime. Use a fresh output directory for each command.

**Check both flags before filtering.** The [P017 Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/#Fig1) and [released instructions](https://github.com/AlvaroRodriguezDelRio/nov-fams-pipeline/blob/60cb02006eeb67998ff37bed911ce6a0c80a3d39/README.md#L75-L89) use a strict cutoff. The [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/) discard ratios above 0.5. The two readings differ at equality. Neither flag alone establishes family inclusion or evidence of selection.

| Supplied or fitted dN/dS | `results_lt_0_5` | `methods_le_0_5` |
| --- | --- | --- |
| Below 0.5 | yes | yes |
| Exactly 0.5 | no | yes |
| Above 0.5 | no | no |

## Screen the published table in Java

```sh
java -jar omicsmatic.jar hyphy screen --stats FESNov_fams_stats.tab --out screened
```

Supply a plain or gzipped UTF-8 TSV with unique family identifiers in `code` and nonnegative, finite decimals in `dnds`. The output `families.tsv` keeps the input order and original decimal text. The counts in `summary.tsv` include `rounding_changes`, the number of strict decisions that would change under four-place half-up rounding.

All 404,085 retained rows in the [study deposit](https://zenodo.org/records/10242439) fall below 0.5, including 1,477 zeros. The largest value, `0.4999584586655862` for `NOVR7D7A`, rounds to `0.5000`. Rounding first would exclude that family under the strict rule. No published row resolves how the authors handled exact equality.

## Read a completed fit in Java

```sh
java -jar omicsmatic.jar hyphy summarize --json fit.json --out readback
```

Use the full JSON from the pinned all-branch BUSTED analysis. Check the engine version and input provenance separately. Both `summarize` and `busted` write `estimate.tsv` with the dN/dS estimate, both flags and the separate BUSTED likelihood-ratio statistic and p-value.

OmicsMatic reads the unrounded global estimate from the [full-codon MG94xREV refit](https://github.com/veg/hyphy/blob/d9538f64ad3c811a12bb8d6fba12db89e4f5fc6f/res/TemplateBatchFiles/SelectionAnalyses/BUSTED.bf#L182-L205) with all branches in the test set. The JSON path is

```text
fits
  MG94xREV with separate rates for branch sets
    Rate Distributions
      non-synonymous/synonymous rate ratio for *test*
        [0][0]
```

This choice excludes the preliminary estimate, rounded console values and averages over branch-site mixture classes. The [released code](https://zenodo.org/records/10224164) does not establish which field the authors extracted. The family deposit lacks paired coding DNA and original fit JSON. Screening its table cannot reconstruct excluded families or reproduce the original fits.

## Install the pinned runtime if permitted

The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC10849945.1/41586_2023_6955_MOESM1_ESM.pdf#page=1) specifies HyPhy 2.5.14. Use Linux x86-64 with Python 3, `zstd`, libcurl, libstdc++ and OpenMP. The [installer](hyphy/install.py) checks the package hashes, places matching templates and legacy compatibility libraries in a private directory and checks the executable version. Keep the libraries private to this runtime.

```sh
python3 docs/literature/hyphy/install.py --allow-download --out hyphy-runtime
```

For offline installation, replace `--allow-download` with `--archive hyphy-2.5.14-ha076c6e_0.tar.bz2 --ssl-archive openssl-1.1.1w-hd590300_0.conda`. If installation is unavailable, **skip the fit**. Leave any partial installation unused.

## Fit one family

```sh
java -jar omicsmatic.jar hyphy busted --runtime hyphy-runtime --alignment codons.fa --tree family.nwk --tree-origin protein --seed 1729 --out fitted
```

Supply at least two aligned standard-code DNA sequences in plain or gzipped FASTA. Use unique IDs without descriptions. Align whole codons, use complete triplets for gaps and remove stop codons, including terminal stops, before alignment. Review warnings for ambiguous codons. Supply an unannotated Newick tree with exactly the same case-sensitive tip IDs, nonnegative lengths and optional numeric support labels. Use `id-map.tsv` to recover the original names when HyPhy needs aliases.

The [ETE3 workflow](ete3.md) explains the two tree choices. Set `--tree-origin protein` for a FastTree protein tree as described in the released instructions, `codon` for a nucleotide tree inferred from the back-translated alignment as described in Methods, or `unspecified` if unknown. This option records provenance. Supply the inferred tree yourself and use codon DNA for either fit.

The optional `--seed` accepts 1 through 2147483647. The example uses a comparison seed. Set `--timeout-seconds` from 1 through 604800 if needed. The default is 86400 seconds. Keep `fit.json` for readback and review `hyphy.log`. The [source records](hyphy/sources.json) and [comparison script](hyphy/verify.py) support an independent check with the [ETE NUP62 example](https://github.com/etetoolkit/cookbook/tree/022ee93e0bf6b48562a1de8e708334aabf889d5f/recipes/data).

## Recheck the published table or the independent control

Use Python 3.11 or newer for the verifier. Run this from the repository root with the uncompressed Zenodo table. This check needs only Java and Python. It compares the original identifiers, decimal tokens and both flags for every family.

```sh
python3 docs/literature/hyphy/verify.py --jar omicsmatic.jar --stats FESNov_fams_stats.tab
```

For a separate fit comparison, save the two NUP62 files listed in [sources.json](hyphy/sources.json) and prepare the [ETE3 runtime](ete3.md) and FastTree 2.1.11. Supply the real executable path for FastTree. The example uses the protein tree. Change `origin` to `codon` to test the other tree, keeping the same codon alignment.

```sh
origin=protein
java -jar omicsmatic.jar ete3 build --protein NUP62.aa.fa --cds NUP62.nt.fa \
  --runtime ete-runtime --tree "$origin" --fasttree /path/to/FastTree --out "control-$origin"
python3 docs/literature/hyphy/verify.py --jar omicsmatic.jar --runtime hyphy-runtime \
  --alignment "control-$origin/codon.fa" --tree "control-$origin/fasttree/results/tree.nwk" \
  --origin "$origin"
```

The verifier checks both input hashes, runs the original program and the adapter with one worker and seed 1729, then compares dN/dS, LRT and p-value to the independent JSON readback. Each model fit can take considerable time. Supply `--direct-json FILE` only to reuse an original HyPhy 2.5.14 fit from the same control, tree, seed and settings. Verify that provenance separately. The comparison prints a JSON summary and removes its temporary working files. Use the regular commands above to retain outputs.

## Warnings and recovery

Read the console diagnostics and, when created, `WARNINGS.md` and `analysis-status.json`. Use results only from a completed run.

- **SKIP3 (exit 3)** means a required file or dependency is unavailable. Check paths, read permissions and installation prerequisites. Supply the missing input or install the pinned runtime if permitted. Otherwise skip the analysis.
- **FAIL2 (exit 2)** means validation or execution failed. Check the reported input row, reading frame, tree labels, runtime, model or options. Inspect `hyphy.log` if present. Correct the cause and retry in a new directory.
