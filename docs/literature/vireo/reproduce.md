# Reproduce the Vireo donor-assignment comparison

Restore `vireoSNP-0.5.8.tar.gz` with the generation-specific command in the reference manifest. Verify the release SHA-256, extract the eight identified example files under `data/`, and verify their listed checksums. Create the Python runtime described in the command guide. The original release contains both the code and its 952-cell, four-donor example. [Reference manifest](REFERENCE-GCS.json) · [Runtime installation](../../vireo.md)

```sh
./gradlew test --tests org.jlinalg.cli.VireoCliTest executableJar
python tools/literature/vireo_compare.py build/cli/omicsmatic-0.4.1.jar \
  "$HOME/vireo058/bin/python" data new-comparison > comparison.json
```

The comparator independently runs the upstream executable and the packaged workflow. It compares every original assignment, probability, summary and learned genotype record for available references, unknown donors, subsets, and genotype priors. Four initializations and one worker are used for the additional genotype-learning controls. It compares cellSNP VCF input with sparse matrix input and reports differences between encodings. The independent labeled mixture contains 24 single-donor cells, three donor pairs and one uncovered barcode. Both GT and GP references must recover each category and all three pair identities. Missing runtime and nonoverlapping reference tests must withhold results.

To verify the pair annotation independently, inspect `add_doublet_GT` in the archive’s `vireoSNP/utils/vireo_doublet.py` and `write_donor_id` in `vireoSNP/utils/io_utils.py`. The genotype model uses combinations of donor indices in their model order. The exporter labels those columns by ordered permutations. For three donors A, B and C, the third modeled pair is B,C whereas the third printed label is B,A. The labeled B,C droplet exercises exactly this case. [Upstream release](https://pypi.org/project/vireoSNP/0.5.8/) · [Qualification record](QUALIFICATION.json)
