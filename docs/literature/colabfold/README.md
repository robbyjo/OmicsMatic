# ColabFold

OmicsMatic reads ColabFold confidence files, measures distances and compares structures in Java. It can also call the original ColabFold 1.5.5 predictor and Amber relaxation program on the human reference proteins used for the apoB100 and JAG1 studies. [Paper roles and scientific results](PAPERS.md) · [Original ColabFold](https://github.com/sokrypton/ColabFold/tree/v1.5.5)

## Choose a command

| Command | Input | Result |
|---|---|---|
| `scores` | Original batch directory or result ZIP | Original model ranks, reconstructed rank bounds, residue pLDDT and directional PAE summaries |
| `distances` | One PDB or mmCIF and a table of residue pairs | One Cα distance in ångströms or an explicit missing-position status per pair |
| `compare-structures` | Two coordinate files and a residue correspondence | Proper rigid-body fit, per-residue deviations, rotation and translation, optional held-out RMSD |
| `predict-original` | A reference human study target, A3M and pinned model weights | Original ranked structures and confidence JSONs, run log and checksums |
| `relax-original` | A matching reference human structure in PDB format | Original Amber-relaxed structure, run log and checksums |

### Confidence and distances

```sh
java -jar omicsmatic.jar colabfold scores --results original-results --out confidence
java -jar omicsmatic.jar colabfold distances --model 9EA7.cif --pairs pairs.tsv --out primary-distances
java -jar omicsmatic.jar colabfold compare-structures --model 9EAG.cif --reference 9EA7.cif --ranges ranges.tsv --out conformer-fit
```

The following tab-delimited pair measures an observed cross-link between author positions 768 and 141 of apoB100. The paper's table contains a valine at position 141. Both the input identity and the actual amino acids are retained in the output. [Original cross-link tables and coordinate measurements](STUDY-COMPARISON.json)

```tsv
id	chain1	residue1	chain2	residue2
published_768_141	A	768	A	141
```

For a correspondence between coordinate files, the first chain and position refer to the mobile model and the second to the fixed reference. The example fits all available positions in the deposited apoB100 precursor numbering. Ranges can include unresolved residues. The command lists them individually. To measure a second domain after fitting the first, add a `use_for_fit` column and enter `1` for the fit rows and `0` for the held-out rows. At least three non-collinear observed pairs are needed for a unique fit. A dot represents a blank chain or insertion code in a pair table. mmCIF chain identifiers use `label_asym_id` and positions use author residue numbers.

```tsv
chain1	start1	chain2	start2	length
A	1	A	1	4563
```

The score guide explains archive input, chain copies, rank uncertainty from rounded confidence values and directional PAE. [Confidence outputs and examples](NATIVE-SCORES.md)

### Original prediction and relaxation

Set `CF` to the qualified Linux installation prefix and `JAR` to the executable OmicsMatic JAR. The two-chain example uses public human JAG1 residues 34–334 and NOTCH2 residues 298–492. The endpoints reconstruct the domain description in P232. The reference manifest's `restore` command retrieves the exact A3M used here. Its 37,799 serialized rows include the query and duplicate records. Both our reader and ColabFold counted 1,749 distinct paired rows, 13,191 JAG1-only and 22,857 NOTCH2-only rows. The prediction settings below cap the alignment actually used in a model. [Domain-selection provenance and MSA recovery](MSA-REFERENCES.json)

```sh
java -jar "$JAR" colabfold predict-original --target JAG1-NOTCH2 \
  --msa P232_domains.a3m --data "$CF/data" --runtime-dir "$CF" \
  --num-models 1 --num-seeds 1 --num-recycle 1 --max-msa 8:16 --out domain-model
java -jar "$JAR" colabfold relax-original --target JAG1-NOTCH2 \
  --pdb domain-model/P232_domains_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_000.pdb \
  --runtime-dir "$CF" --out domain-relaxed
```

For relaxation, use the exact ranked filename in the output of your prediction. Supported target labels are `JAG1`, `NOTCH2`, `APOB` and the ordered `JAG1-NOTCH2` complex. The original worker verifies each chain against the canonical UniProt sequence and checks the upstream modules and offline weights before inference. For a fresh installation, restore the CPython archive from the runtime reference receipt and run the pinned installer on Linux x86-64. It takes `--prefix`, `--refs`, `--cache` and `--micromamba`. [Original runtime guide and installation instructions](ORIGINAL.md) · [Installer and dependency locks](../../../tools/literature/colabfold/original_install.py)

The independent 496-residue JAG1–NOTCH2 run gave mean pLDDT 21.01, pTM 0.20 and ipTM 0.15. The paper reported pTM 0.777 and ipTM 0.795 for its historical complex. All 246,016 aligned-error values were checked, and fitting the ligand to the rat experimental homolog left a receptor RMSD of 45.28 Å. [Confidence comparison](NATIVE-SCORES-P232.json) · [Coordinate comparison](STUDY-P232-PREDICTION.json)

## Warnings and recovery

| Outcome | What to do |
|---|---|
| **Missing input, software or weights (exit 3, SKIP3)** | Read `WARNINGS.md`. Restore the named prerequisite or install the indicated version if permitted. Rerun into a new output directory when it becomes available. |
| **Invalid input or upstream failure (exit 2, FAIL2)** | Inspect the error and `runtime.log` when present. Check chain numbering, A3M layout, model settings and release versions. Use a new output directory for the corrected run. |
| **Completed with warnings (exit 0)** | Review `WARNINGS.md` and the affected table rows. An absent residue has an explicit missing status. Weak confidence and a shallow alignment limit the structural interpretation. |

The native distance and confidence measurements can use existing study data independently of the external prediction runtime. The original papers' recoverable files, exact validation scopes, and direct comparison with independent software are documented per study. [Paper evidence](PAPERS.md) · [Packaged Java checks](BUILD.json)
