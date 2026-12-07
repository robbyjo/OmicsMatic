# Original eQTLEnrichment validation on the P153 immune-cell data

The paper cites the `integrated` branch and a Zenodo release of EngreitzLab/eQTLEnrichment. Both the branch at qualification and Git tag `v1.0` resolved to `b04a2a1aaf4c5a2a811347289981e217579d239b`. All 53 files from the Zenodo distribution matched the pinned Git source byte for byte. The source uses the MIT license. The 56-rule statistical workflow ran with Snakemake 7.32.4, csvtk 0.22.0, bedtools 2.31.1, pandas 1.5.3 and R 4.6.2. The tested targets produce the statistical tables. [Paper](https://doi.org/10.1038/s41588-026-02695-8) · [Zenodo release](https://doi.org/10.5281/zenodo.18320671) · [Pinned source](https://github.com/EngreitzLab/eQTLEnrichment/tree/b04a2a1aaf4c5a2a811347289981e217579d239b) · [Runtime and source fingerprints](ORIGINAL-RUNTIME.json)

## Data and measured outcomes

The evaluation uses the deposited BMMC22_B1_B and BMMC22_NK predictions, their reported fine-grained eQTL Catalogue v7 matches B and NK, and chromosomes 19, 21 and 22. Across those chromosomes the public files contain 2,012,404 B1_B interval–gene scores and 2,211,007 NK scores. Of 213 input eQTL–gene–tissue rows, 150 survived the original distal partition, gene matching and PIP filter. The release assigned distance bins from the absolute difference between the variant BED start and the mean TSS center for the gene. The two directly tested methods were the published scE2G multiome score and the inverse of the published distance field on those same intervals. The latter is an independent distance comparison on the fixed scE2G candidate intervals. [Paper data repository](https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4) · [Prediction deposit](https://data.broadinstitute.org/scE2Gpredictions/BMMC_22_Cell_Types/scE2G/) · [Independent input and result audit](ORIGINAL-SCIENCE.json)

**Background difference.** The authors' listed Synapse file required a login. The originating Broad background annotation archive had moved to a requester-pays bucket. This run used the openly available Ensembl release 115 GRCh38 1000 Genomes Phase 3 VCF. The sensitivity panel retains biallelic, single-base SNP records with an rs identifier and European alternate-allele frequency between 0.01 and 0.99 inclusive. Of 4,616,415 autosomal records, 234,891 were on the three selected chromosomes and 222,947 overlapped the authors' distal noncoding partition. The full VCF and its chromosome index passed the Ensembl release checksums. An independent indexed download reproduced all three selected chromosome BED files byte for byte. Regional enrichment estimates therefore apply to this background and chromosome set. [Author background metadata](https://www.synapse.org/Synapse:syn52264319) · [Public Ensembl release](https://ftp.ensembl.org/pub/release-115/variation/vcf/homo_sapiens/) · [Retained sources and checksums](ORIGINAL-REFERENCES.json)

| Matched sample and method | eQTL coordinates | Coordinates overlapping any original interval | Source all-distance enrichment | Eligible variant–gene pairs | Correct links at the fixed score threshold |
| --- | ---: | ---: | ---: | ---: | ---: |
| B1_B / B, scE2G ≥0.177 | 49 | 8 | 2.8884 | 50 | 6 |
| NK / NK, scE2G ≥0.177 | 85 | 26 | 4.4436 | 88 | 21 |
| B1_B / B, distance ≤54,190 bp | 49 | 8 | 2.8884 | 50 | 6 |
| NK / NK, distance ≤54,190 bp | 85 | 26 | 4.4436 | 88 | 22 |

The release uses all intersecting scores in the all-distance coordinate enrichment numerator. Its linking column applies the fixed score threshold. It reads the headerless common-variant overlap as if a header were present and thus consumes the first row. In each of the four method/biosample intersections the first rs identifier occurred in additional rows. Consequently this quirk had no effect on the all-distance distinct-rs count in this benchmark. All four eQTL overlap files exceeded the source’s 100-byte compressed-size threshold. The original distance-table enrichment standard error adds the background term outside the square root. The independent calculation follows the published code for these outcomes. [Source count code](https://github.com/EngreitzLab/eQTLEnrichment/blob/b04a2a1aaf4c5a2a811347289981e217579d239b/workflow/scripts/enrichment_recall/counts_to_enrichment_distance.R) · [Independent verifier](../../../tools/literature/eqtl-enrichment/original_audit.py)

**Missing and nonfinite results.** The corrected packaged run reproduced all 22 direct output tables byte for byte after decompression. They contain 574 rows, 5,304 finite numeric values, 1,532 labels and 54 missing or nonfinite cells across 13 tables. Retain missing conditional recall when no eQTL–gene pair overlaps at a given threshold, and review `WARNINGS.md` before interpreting sparse bins. The independent interval, count and risk-ratio checks passed all 512 finite and 12 undefined comparisons, with a maximum absolute difference of 2.49 × 10⁻¹⁴. [Paired table checks](ORIGINAL-COMPARISON.json) · [Executed commands and expected inputs](ADAPTER.md)

## Restore and rerun

Restore the 15 input generations using each file's `restore` command in the reference receipt. Create the relative parent directories first, run each command from the working directory and verify its SHA-256. These checks covered all 3,530,283,260 bytes after upload. The source archive contains the original annotation partition, chromosome sizes, TSS definitions, R analysis scripts, Snakemake rules and sample configurations. The retained multiome projections and eQTL slice are ready for the direct benchmark under `inputs/`. The original upstream projections are also retained to permit alternate selections. The complete 22-table regional aggregate result has a separate verified archive on the authorized Linux host, under `~/.local/share/omicsmatic/eqtl-enrichment/p153-bmmc19-21-22/`. [Reference restoration manifest](ORIGINAL-REFERENCES.json) · [Scientific archive checksum](ORIGINAL-COMPARISON.json)

For a clean installation, set `TOOLS` to this project's `tools/literature/eqtl-enrichment` directory, `WORK` to the restored input directory, `EQTL_ENRICHMENT_HOME` to a dedicated installation prefix, and `PYTHON310` to a Python 3.10 interpreter with pip and venv. Use Python 3.11 or newer for the verification scripts. The analysis-table R packages and tool versions are listed in the runtime receipt. The direct workflow retains intermediate variant and interval tables for comparisons.

```sh
python3 "$TOOLS/original_runtime.py" --cache "$WORK/refs" \
    --prefix "$EQTL_ENRICHMENT_HOME" --python "$PYTHON310" --out "$WORK/runtime.json"
python3 "$TOOLS/original_workflow.py" --root "$WORK" --runtime "$EQTL_ENRICHMENT_HOME" --cores 4

java -jar "$JAR" eqtl-enrichment original --source "$EQTL_ENRICHMENT_HOME/source" \
    --snakemake "$EQTL_ENRICHMENT_HOME/bin/snakemake" --bin-dir "$EQTL_ENRICHMENT_HOME/bin" \
    --eqtl "$WORK/inputs/eqtl.tsv.gz" --background "$WORK/inputs/background.regional.bed" \
    --methods "$WORK/inputs/methods.tsv" --predictions "$WORK/inputs/predictions.tsv" \
    --steps 10 --cores 4 --out "$WORK/packaged"
python3 "$TOOLS/original_compare.py" --root "$WORK" --package "$WORK/packaged" \
    --jar "$JAR" --out "$WORK/comparison.json"
```

To regenerate the study-data slices and both population panels before running the independent scientific checker, use a fresh working directory. Download the fine-group P153 eQTL table from the cited release, run `original_inputs.py --root "$WORK" --eqtl "$FINE_EQTL"`, then `original_background.py --root "$WORK" --all-autosomes`. Those commands create the input and background provenance receipts consumed by `original_audit.py --root "$WORK" --runtime "$EQTL_ENRICHMENT_HOME" --out "$WORK/science.json"`. Complete the direct workflow before running this final checker. [Exact P153 eQTL source](https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/eQTL/eQTL_Catalogue_v7/results/2024_1003_fine_tissues/eQTL_catalogue_v7.processed.PIP0.5.tsv.gz) · [Region and cell selection](../../../tools/literature/eqtl-enrichment/original_inputs.py) · [Population background selection](../../../tools/literature/eqtl-enrichment/original_background.py)
