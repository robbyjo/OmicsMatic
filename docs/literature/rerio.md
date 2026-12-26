# Verify the P110 Rerio model

**Model preparation only.** [P110](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/) used the R9.4.1 all-context model `res_dna_r941_min_modbases-all-context_v001` with Guppy 6.5.7 for 5mC and 6mA. Oxford Nanopore [lists the model as deprecated](https://github.com/nanoporetech/rerio/blob/46cfc0c4cd5e6d60cd47512f6b0a7b52c06cda03/basecall_models/README.rst) and identifies Guppy 3.5.1 as the tested version. Compatibility with the authors’ Guppy installation remains unverified. Skip base calling unless you have a separately authorized compatible runtime, eligible inputs and the matching reference. The study used Dorado on a different R10.4.1 batch.

**Read the [Oxford Nanopore terms](https://github.com/nanoporetech/rerio/blob/46cfc0c4cd5e6d60cd47512f6b0a7b52c06cda03/LICENSE.txt) first.** Use `--research-use true` only for permitted internal research with Oxford Nanopore data. Keep the archive and model files private. No vendor model ships with OmicsMatic. If you cannot satisfy the terms, skip this operation.

## Choose one source

Use Java 21 and a fresh private output directory outside the input tree. Each command below works independently. Local sources require no download.

```sh
java -jar omicsmatic.jar rerio --archive model.tgz --research-use true --out prepared --no-config
java -jar omicsmatic.jar rerio --installed prepared/basecall_models --research-use true --verify-only true --out checked --no-config
java -jar omicsmatic.jar rerio --download true --research-use true --verify-only true --out publisher-check --no-config
```

For `--archive`, supply the original package at the [publisher’s pinned pointer](https://github.com/nanoporetech/rerio/blob/46cfc0c4cd5e6d60cd47512f6b0a7b52c06cda03/basecall_models/res_dna_r941_min_modbases-all-context_v001). For `--installed`, supply the directory containing both files. Remove `--verify-only true` to write checked copies under `basecall_models/`. Allow about 146 MB for the pair. A verification-only run writes the same receipt without installing either file.

Read `WARNINGS.md` and `analysis-status.json`. A successful `model.tsv` lists the filename, byte count and SHA-256 of each verified file. It contains no modification calls. The [comparison record](rerio.json) identifies the archive and both file hashes measured from the publisher. The paper gives a model name and no file checksums.

- **SKIP3** means permission was unconfirmed, the required source was unavailable or the download failed. Check the path and access. If network access is restricted, supply a permitted local copy or skip this operation.
- **FAIL2** means the command, package or files failed validation. Check the options and restore the exact model. Never substitute another model under the same name. Retry in a fresh output directory.

## Recheck the package

With Python 3.11 or later, a permitted private copy of the original archive and a new private work directory, run the [independent comparison](../../tools/literature/verify_rerio.py) from the repository root.

```sh
python tools/literature/verify_rerio.py --jar omicsmatic.jar --archive model.tgz --research-use --work private-check
```

Add `--check-download` to compare a fresh publisher download. The verifier reads the archive independently with Python, checks both installed hashes and exercises missing consent, missing input and same-size invalid inputs. Keep `private-check` outside version control and remove its temporary model copies when finished.
