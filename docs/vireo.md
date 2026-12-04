# Assign pooled cell barcodes to donors with Vireo

Two human brain atlases used genotype matching to recover donor identity after STARsolo alignment. One reports Vireo 0.5.8. OmicsMatic runs this version on allele counts and optionally a donor genotype reference. Doublets and uncertain assignments stay in the results. [Atlas of transcriptomic vulnerability](https://doi.org/10.1038/s41586-025-09573-z) · [Atlas of brain genetic regulation](https://doi.org/10.1038/s41588-026-02733-5) · [Paper-by-paper methods](literature/vireo/SOURCE-ROLES.json)

## Install and run

Use a Python environment with `gzip` available on PATH. The qualified Linux installation used Python 3.12, NumPy 1.26.4, SciPy 1.11.4 and Matplotlib 3.9.4. The SHA-256 of the upstream 0.5.8 source distribution is `f83f00a2d398f08735fc3b5cd9326027dfe89094c746eb53a03c7f0393788c65`. [Upstream release](https://pypi.org/project/vireoSNP/0.5.8/)

```sh
python3.12 -m venv "$HOME/vireo058"
"$HOME/vireo058/bin/python" -m pip install numpy==1.26.4 scipy==1.11.4 matplotlib==3.9.4 vireoSNP==0.5.8
"$HOME/vireo058/bin/python" -m pip check
java -jar omicsmatic.jar vireo --method assign --python "$HOME/vireo058/bin/python" \
  --cells cellSNP_mat --donors donor-genotypes.vcf.gz --geno-tag PL --out donor-assignment
```

On the authorized Linux host use `$HOME/.local/opt/omicsmatic/vireo/0.5.8/bin/python`. Supply one pool at a time. The cell input can be a VCF with scalar alternative-allele depth (AD) and total depth (DP), or the cellSNP directory containing its base VCF, barcodes and AD/DP Matrix Market files. The Vireo cell-count format uses a single alternate-allele count per site and cell. Align cell and reference alleles on the same genome build.

Use `--geno-tag GT`, `GP` or `PL` to select called genotypes, probabilities or Phred-scaled likelihoods. A complete donor reference supplies the donor count by default. Use `--n-donors` for a partial reference, to select a subset of a larger reference, or to cluster a pool with unknown donors. With a donor reference, `--learn-genotypes true` uses its genotypes as a prior. Reference-free labels such as `donor0` identify inferred clusters within the pool. Mapping them to named subjects requires independent reference information. Options include seed (default 19), initialization count (50), and worker processes (1).

## Outputs and warnings

- **Vireo 0.5.8 can attach the wrong donor identities to a doublet.** The model computes one posterior for each unordered pair. Its exporter writes an ordered-pair header and looks up the most likely pair in that longer list. Read `results/model-pair-probabilities.tsv.gz` for the posterior columns in model order and `results/model-best-pair.tsv` to compare the original label with the model label. The latter preserves Vireo’s original maximum before rounding, including ties in printed probabilities. `WARNINGS.md` reports how many called doublets have different labels. The original `prob_doublet.tsv.gz` and `donor_ids.tsv` remain available for direct comparison. [Qualification](literature/vireo/QUALIFICATION.json)
- `results/donor_ids.tsv` contains all input cells. `results/singlets.tsv` contains only cells Vireo classified as singlets and preserves barcode suffixes. The manifest records singlet, doublet and unassigned counts. For an existing Vireo 0.5.8 file, run `java -jar omicsmatic.jar vireo --method singlets --input donor_ids.tsv.gz --out selected`. This Java command accepts compressed and plain TSV.
- The manifest records the number of variants used. When matching a reference, inspect the matched and candidate counts, especially if donor calls are weak or unexpectedly few sites overlap.
- **Exit 3 means the external runtime was unavailable.** Install the pinned version and gzip in a permitted environment, pass its Python executable, or skip external assignment. The native singlet reader remains available. **Exit 2 means execution, input or output validation failed.** Inspect the warning and stage logs, correct the inputs and retry in a new directory. Successful results must have a complete set of posteriors and assignments in the input cell order.

The release example and known-mixture controls verify the implementation. Reproducing either study's individual donor calls would require its pool inputs and reference genotypes. [Reproduction instructions](literature/vireo/reproduce.md)

The public four-donor example returned 916 singlets, 34 doublets and two unassigned barcodes. Both cell-input formats agreed on all 952 calls. Eighteen of the 34 called doublets had a different pair label in the original export. All three planted doublets matched their known donor pairs using the model-order annotation. [Full comparisons](literature/vireo/QUALIFICATION.json)
