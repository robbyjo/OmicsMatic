# Original FastTree validation on primate mitochondrial alignments

The two runtimes use Morgan Price's unmodified historical FastTree 2.1.10 and 2.1.11 C files. Both serial builds were made with GCC 13.3.0; neither uses OpenMP. The early 2.1.11 repository snapshot and its later archived copy differ in a help-text spelling. The installed edition uses the archived copy pinned in the manifest. The sources declare GPL version 2 or later. [Author's historical sources](https://github.com/morgannprice/fasttree/tree/e374aac5a817b3a7a025e95ad2cf4b4c49c73323/old) · [Runtime fingerprints](RUNTIMES.json)

## Inputs and interpretation

The PAML authors distribute aligned amino acid and nucleotide sequences for seven primates, including humans. Both matched-tip alignments come from protein-coding mitochondrial genes. They contain 3,331 amino acid sites or 9,993 nucleotide sites per taxon. The nucleotide file documents the sequence accessions and the study by Cao and colleagues; the example README describes the dataset used by Yang and colleagues. The preparation script reads exactly the seven declared taxa, preserves every site and gap-free sequence identity, and removes line wrapping and trailing PAML commentary. [Original control data and provenance](https://github.com/abacus-gene/paml/tree/4c7902fe972737ef5e80bb18f159a6e6acace3d3/examples/mtCDNA) · [Recoverable reference generations](REFERENCE-GCS.json)

For each edition the independent control runs JTT, LG and WAG on the protein alignment and JC and GTR on the DNA alignment. Each model runs once with the historical CAT default and once with the original `-gamma` option. That option computes the Gamma20 likelihood and rescales branch lengths after the search. Original defaults supply the support resampling and seed settings. The comparator checks exact Newick bytes, tip membership, unrooted branch lengths, every local support value, executable banner, and evidence for the actual Gamma20 calculation. A recommendation to use `-gamma` in the original CAT log is distinguished from a computed Gamma20 result. [Original method and documentation](https://morgannprice.github.io/fasttree/) · [Comparison program](../../../tools/literature/fasttree/original_controls.py)

All 20 packaged trees were byte-identical to direct runs. Across those trees the comparison checked 140 tip identities, 220 branch lengths and 80 local support values. One-taxon, two-identical and two-distinct inputs reproduced the six additional original trees. Two deliberately conflicting normalized sequence names caused input failure in both editions. Supplying the wrong executable version returned exit 3 and produced no tree in either direction. [Measured comparison](ORIGINAL-COMPARISON.json)

Both releases emitted the original warning for an ignored `?` nucleotide in `WARNINGS.md` and produced the same tree as direct execution. A separate gzip-compressed run used seed 41 and the default JTT model. Both the compressed-file SHA-256 and the decompressed alignment SHA-256 matched the packaged provenance. The tree was byte-identical to direct seeded 2.1.11 execution. [Measured comparison](ORIGINAL-COMPARISON.json)

GCC 13.3.0 reports a `-Wstringop-overflow` static-analysis warning at the original `CreateGTR` call to `CreateTransitionMatrix` in both source files. The installers retain the authors' source and the benchmark exercises GTR with both rate treatments. [Build record](RUNTIMES.json)

## Restore and run

The private Linux executables are `~/.local/opt/omicsmatic/fasttree/2.1.10/bin/FastTree` and `~/.local/opt/omicsmatic/fasttree/2.1.11/bin/FastTree`. To rebuild, supply GCC and the C math library. The installer verifies the historical source SHA-256, compiles privately and checks the reported edition before publishing the runtime manifest. Select a fresh prefix if an earlier incomplete installation exists. The public reference inventory includes complete generation-specific GCS restore commands.

```sh
python3 tools/literature/fasttree/original_references.py refs
python3 tools/literature/fasttree/runtime_install.py 2.1.10 --sources refs
python3 tools/literature/fasttree/runtime_install.py 2.1.11 --sources refs
python3 tools/literature/fasttree/original_controls.py prepare refs prepared
python3 tools/literature/fasttree/original_controls.py original prepared direct
python3 tools/literature/fasttree/original_controls.py compare \
  prepared direct omicsmatic.jar packaged comparison.json
```
