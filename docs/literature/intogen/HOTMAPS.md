# HotMAPS spatial clustering in IntOGen v2023

[Paper P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) reports HotMaps3D as one of seven components contributing to coding driver calls. The implementation follows the [IntOGen v2023 stage](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/hotmaps/hotmaps.sh) and the [original spatial method](https://pmc.ncbi.nlm.nih.gov/articles/PMC4930736/). The exact study installation, random state and patient inputs have not been verified.

**Review the warnings before using any score.** IntOGen assumes cohort filtering already happened. The packaged scripts pass a threshold of 1,000 but disable hypermutator removal. The original [correction script](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/hotmaps/scripts/multiple_testing_correction.py) flushes a group only when the next group begins. This drops the final sorted gene, transcript and codon group before multiple testing. Both implementations preserve this behavior and the command reports the omitted identifier. A missing gene is not evidence that its test was negative.

## Prepare hg19 mutation records in Java

```sh
java -jar omicsmatic-0.4.1.jar intogen hotmaps-prepare \
  --vep TEST.parsed.tsv --chain hg38ToHg19.over.chain.gz --out prepared
```

Supply tab-delimited parsed VEP records with `#Uploaded_variation` in the form `id__sample__REF__ALT__position`, unprefixed chromosome in `Location`, `STRAND`, `SYMBOL`, `Feature`, `Consequence`, `Amino_acids` and `Protein_position`. Use one-based coordinates and reciprocal UCSC chains in the specified directions. The [formatter](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/core/intogen_core/formatters/hotmaps.py) retains uppercase single A/C/G/T alleles with exactly one mapped start. It takes the first comma-separated consequence and constructs a short protein change for missense records. Review missing protein changes and any reverse or cross-chromosome projections. IntOGen keeps the source chromosome and alleles. A general variant converter may require other transformations.

The ten-column `cohort.in.maf` includes nonmissense records. Use it as the plain-text input below, or supply the same `--vep` and `--chain` arguments in place of `--mutations`. The original mapping step uses only missense variants, shortens TCGA sample identifiers and deduplicates variants. The two mapping scripts use different duplicate keys. The official formatter omits Strand. The pinned pandas release warns and writes nan for this field in MuPIT. Inspect coverage and sample identifiers before interpreting any call.

## Run the original scoring workflow

Use a **private, isolated Python 2.7 environment** with trusted inputs. The legacy interpreter is unsupported. Keep it separate from your system interpreter. The adapter does not install software or retrieve reference data. Install the [original dependencies](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/hotmaps/Singularity) in that environment. The tested versions include Python 2.7.18, NumPy 1.16.5, pandas 0.24.2, Biopython 1.76, tqdm 4.48.2, futures 3.3.0, bgreference 0.7, bgdata 1.5.0 and pyliftover 0.4. Use the versions and source hashes in the [comparison record](HOTMAPS.json) for exact details.

Prepare the matching [IntOGen reference set](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/datasets/hotmaps/hotmaps.mk) under a common directory. No production data are distributed here.

| Path under --datasets | Contents |
| --- | --- |
| hotmaps/mupit_database.db | Offline checkpointed SQLite database containing Genome2PDB and PDB_Info. Allow space for a private copy because upstream changes journal mode. |
| hotmaps/fully_described_pdb_info.txt | Structure ID, chain, annotation fields, relative PDB path in column 5 and chain description in column 6. |
| hotmaps/pdb/ | The annotated structure files, plain or gzip. |
| hotmaps/coordinates.txt.gz | Headerless chromosome, start, end, strand, structure ID and chain. |
| liftover/hg19ToHg38.over.chain.gz | Return mapping for the three genomic bases of each retained residue. |

Point `--hg19` at the local bgreference chromosome directory containing unwrapped files such as `chr1.txt`. Supply the same cohort’s uncompressed signature JSON, with triplet and alternate keys such as `"CCC>T"` and finite nonnegative weights. Use a cohort name beginning with a letter and containing letters, digits, underscores or hyphens. Reserve REF for upstream pooled regions. Use a fresh output path.

```sh
java -jar omicsmatic-0.4.1.jar intogen hotmaps-original \
  --mutations prepared/cohort.in.maf --cohort TEST --datasets DATASETS \
  --hg19 HG19_TEXT --signature signature.json --seed 17 \
  --python PATH_TO_PRIVATE_PYTHON2 --out result
```

Java validates the input and unpacks the hash-checked GPL source. The launcher calls the scripts directly with the v2023 settings. It runs one worker in the same process to preserve the upstream global options on Windows, uses the supplied local bgreference cache and explicitly seeds NumPy. The source's own seed option does not initialize these draws. The launcher keeps the original order of structures and the signature-weighted sampling logic. Preserve that order, interpreter, input hashes and seed when comparing runs. Use `--timeout-seconds` to bound external execution.

Each structure uses 10,000 simulations and a 10 Å neighborhood. The source pools densities over occupied residues, looks up an empirical tail, takes minimum probabilities over annotations and applies Benjamini–Hochberg correction before building regions at q ≤ 0.05. A separate Java implementation checks the correction table. Each run records the selected structure count, software versions and hashes for the structure and chromosome files.

## Read and check the results

- Pass `TEST.out.gz` to [intogen fit](FIT.md) with `--hotmaps` and the other six results from the same cohort. Genes without regions may have multiple transcript-level rows. Review duplicates before fitting.
- `TEST.clusters.gz` carries residue-level results, including nonsignificant rows, with genomic positions in both builds. A single nonunique or missing base mapping drops the entire row. Review the omitted count.
- `coverage_info.txt`, `hotspots.tsv`, `TEST.maf.mupit`, `corrected.tsv`, `native-corrected.tsv`, `cutoffs.tsv` and `regions.tsv` support inspection. Protect MuPIT rows and logs as sample data. Keep `runtime.json` and `manifest.yaml` with the results.

Run the Java correction separately on existing v2023 files. The cohort comes from the MuPIT filename before its first dot.

```sh
java -jar omicsmatic-0.4.1.jar intogen hotmaps-correct \
  --hotspots result/hotspots.tsv --mupit result/TEST.maf.mupit --out checked
```

**SKIP3** means a requested input, runtime, module or reference is unavailable. Supply the missing prerequisite or omit this analysis. **FAIL2** means invalid input, failed execution, incomplete structure scoring or a failed consistency check. Inspect stderr, `WARNINGS.md`, `analysis-status.json` and any `hotmaps.stderr` or `hotmaps.stdout` logs. Correct the issue and rerun in a new directory. Neither status publishes partial gene tables.

## Reproduce the comparison

With Python 3 for the [verifier](../../../tools/literature/intogen/verify_hotmaps.py) and the private Python 2 environment for the original scripts, run the following from the checkout. The verifier creates [synthetic data](../../../tools/literature/intogen/hotmaps_fixture.py) in a new directory. No network or study data are needed.

```sh
python tools/literature/intogen/verify_hotmaps.py --jar build/cli/omicsmatic-0.4.1.jar \
  --python PATH_TO_PRIVATE_PYTHON2 --work check-hotmaps
```

The comparison uses six artificial structures with 26 observations. It checks direct source execution against both input routes, the omitted final group, Java correction, the gene and residue outputs, all 30 projected codon bases, missing prerequisites and conflicting inputs. Remove the generated rehearsal directory after review. These checks establish implementation behavior on the fixture. They do not establish clinical or study-specific validity.
