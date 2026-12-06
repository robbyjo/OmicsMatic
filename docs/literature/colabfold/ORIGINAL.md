# Original ColabFold inference and Amber relaxation

ColabFold 1.5.5 ran its original AlphaFold2-pTM and AlphaFold2-Multimer-v3 neural networks on CPU with the published parameters. The two commands accept native human JAG1, NOTCH2, apoB100, and the ordered JAG1–NOTCH2 pair. The worker checks each chain against its curated UniProt sequence and records the possible one-based start positions. Contiguous domains from those proteins are supported. [Original release](https://github.com/sokrypton/ColabFold/tree/v1.5.5) · [Human JAG1](https://www.uniprot.org/uniprotkb/P78504/entry) · [Human NOTCH2](https://www.uniprot.org/uniprotkb/Q04721/entry) · [Human apoB100](https://www.uniprot.org/uniprotkb/P04114/entry)

## Run with a local alignment

```sh
java -jar omicsmatic.jar colabfold predict-original \
  --target JAG1-NOTCH2 --msa domains.a3m \
  --runtime-dir "$CF" --data "$CF/data" \
  --model-type alphafold2_multimer_v3 --num-models 1 --num-recycle 1 \
  --num-seeds 1 --random-seed 0 --max-msa 8:16 --out complex-result
```

The upstream binary receives the complete A3M. ColabFold selects alignment features according to its model settings. In particular, `--max-msa 8:16` caps the cluster and extra alignment dimensions at 8 and 16. Single-chain A3M files start with a FASTA query header. A two-chain file starts with the original tab-separated length and cardinality record, followed by the concatenated query. Homologs can contain gap columns and lowercase insertions. Use a supplied, previously searched A3M for offline inference. The output includes the original alignment, model settings, unrelaxed ranked PDBs, per-model confidence JSONs, full aligned-error JSON, confidence plots, citations and log. `--num-relax` additionally requests upstream Amber refinement of top-ranked structures.

With published weights and runtime installed, all model operations are local. The original program accesses the completion marker and then reads all five parameter files in a model family, even when scoring one model. Select a fresh output directory for each run. A missing or altered dependency or parameter yields exit 3. Invalid input or an incomplete original model run yields exit 2. The package checks each requested score/PDB pair, residue counts and the dimensions of the predicted aligned-error arrays.

## Relax existing coordinates

```sh
java -jar omicsmatic.jar colabfold relax-original --target JAG1 \
  --pdb domain.pdb --runtime-dir "$CF" --out refined-domain
```

This runs the original separate `colabfold_relax` command on the supplied coordinates and emits `relaxed.pdb`. Its CPU defaults are 2,000 maximum iterations, tolerance 2.39, restraint stiffness 10 and three outer iterations. It uses OpenMM 7.7.0 and PDBFixer 1.8.1. The source CLI with OpenMM 8.2.0 exhausted 100 attempts because its tolerance unit is incompatible. The working runtime uses the upstream notebook’s OpenMM 7.7 series. Added hydrogens can vary between independent Amber runs.

## Qualification

| Human control | Alignment | Residues | Source output |
| --- | --- | ---: | --- |
| JAG1 DSL, P78504 residues 185–229 | Query only | 45 | pTM model 1, mean pLDDT 46.5 |
| JAG1 DSL and NOTCH2 EGF12, Q04721 residues 456–492 | Query plus the two chain-specific rows | 82 | Multimer model 1, mean pLDDT 40.2, ipTM 0.066 |
| Same two domains | Three paired human, mouse and rat rows plus six unpaired rows | 82 | Two multimer models, original logged ipTM 0.0687 and 0.0522; score JSON stores 0.07 and 0.05 |
| Mature apoB100 N-terminal control, P04114 residues 28–85 | Query only | 58 | pTM model 1 with seed 7, zero recycles and integrated Amber |

All five original unrelaxed coordinate files, score JSONs, 12 confidence PNGs and four complete aligned-error files were byte-identical in the direct and packaged controls. The score JSONs cover 349 residue scores and 25,561 pairwise error values across five models. Compact subdomains gave low confidence. The JAG1 and apoB100 fragments are explicitly bounded software controls. The three-species paired domain alignment can be regenerated from seven public UniProt entries using `original_benchmark.py inputs`; no historical paper alignment is assumed.

A separate CPU prediction covered 301 residues of human JAG1 (P78504, 34–334) and 195 residues of human NOTCH2 (Q04721, 298–492). A fresh public MMseqs2 search provided 37,799 alignment rows. With one multimer-v3 model, seed 0, one recycle, no templates and alignment limits of 8 main and 16 extra sequences, upstream inference took 4,248.8 seconds. The 496 coordinate confidence values agreed exactly with the score file, and both upstream aligned-error files agreed at all 246,016 entries. The mean pLDDT of 21.0, pTM of 0.20, ipTM of 0.15 and mean predicted aligned error of 26.3 Å indicate low confidence in the structure and interface. The domain boundaries and alignment are independently reconstructed. The historical study's exact alignment, construct boundaries and seed remain unavailable. [Model and input provenance](ORIGINAL-DOMAINS.json)

The final producer repeated the JAG1 prediction and default separate Amber refinement. Both independent refinements retained the same 673 atom identities. Across 364 heavy atoms, their unaligned RMS coordinate difference was 0.0245 Å, and the Cα RMS difference was 0.0109 Å. Repeating the direct source program gave 0.0168 Å heavy-atom and 0.00955 Å Cα differences. The final numeric preflight also returned its documented exit codes in all eight negative cases. [Complete source comparisons](ORIGINAL-COMPARISON.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json)

## Restore the runtime

On Linux x86-64, use Python 3.12 to run the installer and a local micromamba executable. Obtain the pinned standalone CPython archive with the literal generation-specific restore command in the reference manifest. The installer creates a new prefix, checks 72 Python distribution archives, including the original build tools, against SHA-256, installs the explicit 41-package CPU Amber environment and checks all its compressed package bytes. It retrieves both published parameter archives directly from the verified Google object generations and writes a per-family parameter receipt. Allow storage for the two temporary archives (7.82 GB combined). The persistent deployment includes the CPU inference and refinement runtime and ten parameter arrays. [Reference generations and restores](ORIGINAL-REFERENCES.json) · [Runtime versions](ORIGINAL-RUNTIME.json)

```sh
python3.12 tools/literature/colabfold/original_install.py \
  --prefix "$CF" --refs /path/to/restored-public-references \
  --cache /path/to/temporary-cache --micromamba /path/to/micromamba
```

ColabFold is distributed under MIT. Its AlphaFold implementation derives from Apache-2.0 source. DeepMind’s trained parameters are provided under CC BY 4.0. Cite the papers listed in each inference output’s `cite.bibtex` and preserve attribution to the original software, weights and UniProt records. [Mirdita et al., *Nature Methods*](https://doi.org/10.1038/s41592-022-01488-1) · [AlphaFold source and parameter terms](https://github.com/google-deepmind/alphafold#license-and-disclaimer)
