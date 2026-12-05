# Souporcell donor assignment

OmicsMatic runs the original Souporcell 2.5 clustering and doublet programs on paired allele counts. For an aligned BAM, `souporcell count` uses VarTrix 1.1.22 to count alleles at supplied variant sites. `souporcell match` uses native Java to rank possible donor pairs across two completed runs. P008 and P032 reported using Souporcell without naming a version. Version 2.5 is the reference for this implementation. [Original Souporcell source](https://github.com/wheaton5/souporcell/tree/12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e) · [Original VarTrix source](https://github.com/10XGenomics/vartrix/tree/v1.1.22)

## From an aligned BAM

Provide a coordinate-sorted indexed BAM, the matching indexed reference FASTA, an ordered variant VCF and a barcode list in the intended matrix column order. Use the same assembly and chromosome names throughout. The source defaults use mapping quality 30 and UMI counting. Use a BAM with cell barcode and UMI tags for this mode. For compatible CB-tagged data without UMIs, choose `--umi false` and record that choice.

```sh
java -jar omicsmatic.jar souporcell count \
  --bam pooled.bam --vcf sites.vcf --fasta genome.fa --barcodes barcodes.tsv \
  --out counts

java -jar omicsmatic.jar souporcell assign \
  --ref counts/results/ref.mtx --alt counts/results/alt.mtx \
  --barcodes counts/results/barcodes.tsv --donors 4 --out assignments
```

## From existing allele matrices

Start at `assign` for paired VarTrix coverage matrices. Each row represents one variant and each column one cell. Both files must list the **same locus and cell in the same order** for every stored record. Include explicit zeros wherever only one allele was observed. Independently sparse matrices need to be aligned to their coordinate union before use. OmicsMatic accepts plain or gzip-compressed files, a general integer or real Matrix Market banner, and nonnegative integer count tokens. It validates indices and both input lengths before running either program. Keep a one-column barcode file without a header.

Supply the number of pooled donors with `--donors`. The defaults are one worker, 100 restarts, minimum reference and alternate support in 10 cells each, and seed 4. The original pipeline explicitly sets the two support thresholds to 10. Invoking its standalone clustering binary without these flags uses 4 for each. Specify both when comparing tools, especially on sparse data. The source release uses seed values from 0 to 255. A change in worker count can change the fit even with the same seed. Record the settings and retain the manifest.

| Output | How to use it |
| --- | --- |
| `results/clusters_tmp.tsv` | Headerless original clustering output. Columns give barcode, best zero-based cluster and one log likelihood per cluster. |
| `results/clusters.tsv` | One original troublet call per input barcode, with status, cluster assignment, singlet and doublet posteriors, model log probabilities and cluster columns. |
| `manifest.yaml` | Input and executable checksums, dimensions, effective fitting settings, counts by assignment status and output checksums. |
| `clustering.log` and `doublets.log` | Original programs’ diagnostic output. Inspect these with `WARNINGS.md` when present. |

Cluster labels are local to each fit. A doublet may have two labels, such as `1/3`. An unassigned cell retains the upstream candidate assignment and uncertainty. Preserve both the well and barcode when joining calls across wells.

## Across wells

```sh
java -jar omicsmatic.jar souporcell match \
  --experiment1 well-a --experiment2 well-b --shared 2 --out matching
```

Each input directory needs the locus VCF, the paired count matrices and `clusters.tsv` in their original row order. Where cells have no singlet assignment or the overlap has insufficient coverage, inspect the reported warning and candidate losses. The author script returns the lowest-scoring candidate pairs and permits repeated donors. [Input conventions and interpretation](MATCH.md)

## Runtime and recovery

For `assign`, install the pinned Linux x86-64 release from the project checkout. Use a new prefix. The installer verifies the source, binary archives and compiled executables. Both tagged binaries print `2.4` in their own version banners. The checked release hashes identify the 2.5 build.

```sh
python3 tools/literature/souporcell/install_runtime.py \
  --prefix "$HOME/.local/opt/omicsmatic/souporcell/2.5"
```

An alternative installation directory can be selected with `--bin-dir` or `SOUPORCELL_BIN_DIR`. Select the VarTrix binary with `souporcell count --executable /path/to/vartrix`. [VarTrix installation, controls and file conventions](COUNT.md) Cross-well matching requires only the packaged Java application.

**SKIP3 means the analysis was skipped.** Read `WARNINGS.md`, restore the named files or install the specified runtime where permitted, and rerun with a new output directory. **FAIL2 means the analysis failed.** Check the named input or stage log, correct the issue, and rerun. Completed runs can also warn about limited coverage or nonfinite values. Review those warnings before interpreting donor identity.

Original BAM remapping, de novo variant calling and ambient RNA/genotype consensus are additional stages in the authors’ pipeline. The three commands above cover supplied-site allele counting, donor clustering with doublet calls and cross-well candidate scoring. [Original pipeline stages](https://github.com/wheaton5/souporcell/blob/12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e/souporcell_pipeline.py)

## Qualification

On a public four-donor human dataset with 952 barcodes, both packaged assignment tables matched two direct runs of the original binaries byte for byte. Souporcell called 837 singlets, 18 doublets and 97 unassigned cells. Among the 822 cells that Souporcell and genotype-informed Vireo both called singlets, 813 received matching donor identities after reconciling cluster labels. This measures agreement between methods. [Assignment comparison](ASSIGN-PACKAGED.json)

The counting command reproduced the original VarTrix files under three counting settings and preserved its zero-coverage outcome. For cross-well scoring, all 16 candidate losses across both experiment orders matched the original script. The cross-well control used disjoint cells from one dataset with known label permutations. [Allele-count comparison](COUNT-PACKAGED.json) · [Cross-well comparison](MATCH-PACKAGED.json) · [Packaged tests and recovery behavior](BUILD.json)

**Sparse allele coverage can leave most cells unassigned and miss doublets.** In the 384-cell human PBMC control, only seven loci met the source pipeline thresholds. The original and packaged programs called three singlets and left 381 cells unassigned. In the two-source HipSci control, 66 of 68 held-out singlets that received calls matched their source, out of 128 held-out source singlets. Neither program called any of the 32 constructed mixed-donor profiles a doublet. Inspect the retained loci, assignment counts and the evidence available for each pool. [Human data, threshold comparison and denominators](HUMAN-BENCHMARK.md) · [Historical study roles](STUDIES.md)
