# Check the P054 medaka model

**Model supply only.** [P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Par54) names `r941_min_sup_g507` and identifies a modified longread_umi 0.3.2 pipeline. The medaka software release and study file checksum remain unknown. **Skip the modified pipeline until its exact revision and inputs are available.** This command performs no model inference and produces no consensus sequences.

We checked Oxford Nanopore’s [1.4.4 archive](https://github.com/nanoporetech/medaka/blob/cd07dc4fa62954cbc95990fedc04c6b19371d2cf/medaka/data/r941_min_sup_g507_model.tar.gz) and [1.12.1 archive](https://github.com/nanoporetech/medaka/blob/aa4da2429a5e32d02369ff0b67fad6edc6c4a94e/medaka/data/r941_min_sup_g507_model.tar.gz). They contain the same TensorFlow package. Matching this file cannot distinguish the two releases. See the [release terms](https://github.com/nanoporetech/medaka/blob/aa4da2429a5e32d02369ff0b67fad6edc6c4a94e/LICENSE.md) and [comparison with file hashes](medaka.json).

## Choose one source

Use Java 21. Each command needs a new output directory. Only `--download true` contacts the publisher. It retrieves the archive from a fixed commit of the 1.12.1 release. Where downloads or installation are prohibited, verify an eligible local copy or skip the operation.

```sh
java -jar omicsmatic.jar medaka --download true --verify-only true --out publisher-check --no-config
java -jar omicsmatic.jar medaka --archive r941_min_sup_g507_model.tar.gz --out prepared --no-config
java -jar omicsmatic.jar medaka --installed prepared/models --verify-only true --out local-check --no-config
```

The default writes an unchanged `models/r941_min_sup_g507_model.tar.gz`. Use `--verify-only true` to omit the copy. For `--installed` supply the folder containing the archive. Set the output outside that folder.

The command checks the compressed file’s size and SHA-256 before inspecting five regular files and the directory layout. It reads the contents as bytes without extracting paths or deserializing the metadata. Compare each filename, size and hash in `model.tsv`. Read `WARNINGS.md` and `analysis-status.json` before using the output.

- **SKIP3** means the source is missing or the publisher is inaccessible. Check the location or supply a permitted archive.
- **FAIL2** means validation failed. Check for conflicting options, a Git LFS pointer, a PyTorch package or a different model. Restore the original TensorFlow archive and retry in a fresh directory.

## Repeat the comparison

With Python 3.11 or newer run the [independent archive checker](../../tools/literature/verify_medaka.py) from the repository root.

```sh
python tools/literature/verify_medaka.py --jar omicsmatic.jar --archive r941_min_sup_g507_model.tar.gz --work private-check
```

Add `--check-download` for the publisher check. The verifier independently reads the package with Python, compares the Java receipt, verifies the installed archive and checks missing and invalid input handling. Remove the temporary work directory after validation.
