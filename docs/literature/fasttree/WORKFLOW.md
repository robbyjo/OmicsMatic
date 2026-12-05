# Inferring a tree with FastTree

OmicsMatic can run the original serial FastTree 2.1.10 or 2.1.11 on an aligned protein or nucleotide FASTA. The Java command checks the alignment, passes the requested model to FastTree and verifies the resulting tree. The input must already be aligned. Plain and gzip-compressed files are accepted.

## Install and run

On Linux, install the edition you need in your private software directory with Python 3, GCC and the C math library. The installer checks the historical source digest and the compiled program's version. For an existing installation, pass the path using `--executable` or set `FASTTREE_EXECUTABLE`. The command otherwise tries the versioned private installation and then the system path. [Installer](../../../tools/literature/fasttree/runtime_install.py) · [Tested releases](RUNTIMES.json)

```sh
python3 tools/literature/fasttree/runtime_install.py 2.1.10
java -jar omicsmatic-0.4.1.jar fasttree infer \
  --alignment aligned-markers.faa.gz --type protein --model jtt \
  --version 2.1.10 --gamma --out marker-tree
```

For nucleotide sequences, this example requests the GTR model. The default edition is 2.1.11. The seed option accepts integers from 0 to 2147483647 and leaves the upstream default in effect when omitted.

```sh
python3 tools/literature/fasttree/runtime_install.py 2.1.11
java -jar omicsmatic-0.4.1.jar fasttree infer \
  --alignment aligned-dna.fa --type nucleotide --model gtr \
  --seed 42 --out dna-tree
```

Protein models are JTT (default), LG and WAG. Nucleotide models are JC (default) and GTR. Both original releases use the CAT approximation during inference. The optional `--gamma` asks the original program to compute its Gamma20 likelihood and rescale the branch lengths after the search. A one-unique-sequence run can produce a tree without a Gamma20 estimate. [Original comparison and controls](ORIGINAL.md)

Use a fresh output directory. Give each FASTA record a unique identifier before the first space, tab, parenthesis, comma or colon. All sequences must have the same nonzero aligned length. Success writes the original Newick to `results/tree.nwk`, the measured model and tree statistics to `results/summary.json`, and the program's diagnostics to `original.log`. The command checks the actual release, model, sequence counts, complete tip set, branch lengths and local support values. The manifest records input and executable fingerprints. The summary records the decompressed alignment and tree fingerprints.

## What to do when a run is skipped or fails

- **SKIP3 (exit 3).** Supply the missing alignment or install the requested FastTree edition. If the version banner identifies another edition, pass the matching binary with `--executable`.
- **FAIL2 (exit 2).** Read `WARNINGS.md` and the original log when available. Check for duplicate FASTA identifiers, unequal lengths or unsupported symbols. If the original process timed out, review the log and supply a suitable `--timeout-seconds`. Correct the cause and use a fresh output directory. The results directory is published only after validation.
- **Original-program warnings on a successful run.** Read `WARNINGS.md` for characters FastTree ignored and check their meaning in the alignment. A successful exit can also carry a warning that the original could not estimate Gamma20 on a small alignment.

## Evidence from the paper catalog

Three studies named FastTree. For P017 the paper describes codon alignments, while its released workflow describes protein-tree inference and backtranslation. Both descriptions are retained in the catalog. The LG protein model named in P026 was checked independently on a public primate alignment. [Paper usage records](SOURCE-ROLES.json) · [Model comparisons](ORIGINAL-COMPARISON.json)

For P037, the authors inferred a marker-protein tree with CheckM and FastTree 2.1.10. They then rooted and plotted it with separate R tools. Six cultured-isolate assemblies and the outgroup could be recovered. The displayed six-isolate topology and its distance rankings provide a comparison for the seven-genome fit. Eleven original metagenome-assembled genomes and the authors' machine-readable tree were unavailable for this fit. Distances estimated from the plotted scale have limited precision. [Reconstruction and historical inputs](P037.md) · [Published panel measurements](P037-FIGURE.json) · [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764277/)
