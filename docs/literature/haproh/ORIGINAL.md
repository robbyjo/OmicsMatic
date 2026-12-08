# Autosomal ROH with the original hapROH engine

The command runs the authors’ Python and Cython implementation, release 0.70. It verifies the installed software version and the SHA-256 of all 32 released Python modules before opening the analysis. The genotype caller supports standard and low-memory reference representations. [Source and license](ORIGINAL-SOURCE.json) · [Authors’ vignette](https://github.com/hringbauer/hapROH/blob/v0.70/Notebooks/Vignettes/callROH_vignette.ipynb)

## Private installation and example

On Linux, use Python 3.12 with a C compiler, matching Python headers, curl and pip. This recipe verifies the source archive and compiles the extension with the pinned NumPy ABI. The original analysis imports matplotlib and pysam even when it reads EIGENSTRAT genotypes. If a suitable environment is already installed, select it with `--python` or `OMICSMATIC_HAPROH_PYTHON`. [Private installation script](../../../tools/literature/haproh/install_runtime.sh)

```sh
sh tools/literature/haproh/install_runtime.sh "$PWD/haproh-env"
java -jar omicsmatic-0.4.1.jar haproh original \
  --iid I1178 --chroms 20 --target /data/Levant_ChL \
  --reference /data/all1240/chr --meta /data/all1240/meta_df_all.csv \
  --python "$PWD/haproh-env/bin/python" --out results
```

Supply a fresh output directory. The target prefix selects its `.geno`, `.snp` and `.ind` files in packed or unpacked EIGENSTRAT format. For an HDF5 file, choose `--target-format hdf5`. A directory of `IID.chrN.hdf5` files uses `--target-format hdf5-by-chromosome`. Set `--emission` and `--readcounts` to match the measurement type. The defaults use haploid observations and ignore read counts. The reference prefix selects `chrN.hdf5` for each requested autosome. A single full reference filename also works for one chromosome.

- **Memory and reference.** Dense mode needs `calldata/GT`. Use `--lowmem true` with `calldata/GTbinary`. The archived low-memory references recover the original phased alleles exactly when unpacked. `--n-ref`, `--diploid-ref` and `--exclude-pops` select the reference individuals and haplotypes.
- **Observations.** Choose source models `haploid`, `diploid_gt`, `readcount` or `readcount_contam`. Read-count and contamination inference require corresponding counts and suitable reference populations. `--seed` initializes Python and NumPy before the source call. For single-process repeatability with randomized target allele selection, use `--threads 1`. `--random-allele false` selects the original unshuffled target alleles.
- **Calling and uncertainty.** `--roh-in`, `--roh-out` and `--roh-jump` use rates per Morgan. `--error-rate`, `--ref-error-rate` and `--cutoff-post` control emissions and the posterior threshold. Gap and length options are in Morgans. Run `haproh original --help` for all switches.

Each `IID/chrN/` directory contains the original `roh.csv`, `posterior0.csv`, `map.csv` and `pos.csv`. `posterior0.csv` contains the probability of the non-ROH state for each analyzed marker. The combined `IID_roh_full.csv` retains intervals across the requested autosomes. `manifest.yaml` records effective settings and input file hashes.

**SKIP3** identifies a missing input, Python runtime, source-integrity failure or missing dependency. Follow `WARNINGS.md`, inspect `runtime.log` when present, and restore the named file or rebuild the isolated environment. **FAIL2** identifies invalid scientific options, a timeout or an upstream failure. Read `caller.log` and retry in a fresh output directory. A completed run with zero intervals retains the posterior and returns an explicit warning.

## Empirical inputs

The authors’ vignette uses 22 measured ancient people from Peqi’in Cave. It identifies I1178 as a high-ROH individual and demonstrates chromosome 20. The controls use that released panel and include an independent individual, I0644, on chromosome 22. Genotype-derived outputs stay in the authorized private archive. [Target generations](ORIGINAL-TARGET-REFERENCE.json) · [Packed chromosome 20](ORIGINAL-CHR20-REFERENCE.json) · [Packed chromosome 22](ORIGINAL-CHR22-REFERENCE.json)

The original caller and packaged command produced byte-identical posterior, map, position, target-genotype and ROH tables for all six chromosome runs, and byte-identical combined tables for all five profiles. Both measured targets had zero heterozygous calls at the intersected loci. [Comparison and digests](ORIGINAL-COMPARISON.json) · [Private result archive](ORIGINAL-RETENTION.json)

| Measured individual and analysis | Observed markers | ROH intervals |
| --- | ---: | --- |
| I1178, chr20, 64 reference individuals, seed 19, dense | 19,815 | 1 interval, 23.49 cM |
| I1178, chr20, same profile, low-memory | 19,815 | 1 interval, 23.49 cM |
| I0644, chr22, 64 reference individuals, unshuffled alleles, no seed | 9,859 | 0 intervals |
| I1178, chr20, all 2,504 reference individuals, low-memory | 19,815 | 1 interval, 26.10 cM |
| I1178, chr20 and chr22, 32 reference individuals, seed 21 | 19,815 and 11,929 | 16.75 cM on chr20 and 10.12 cM on chr22 |

The final plot-corrected executable also ran the positive I1178 chromosome 20 case independently. All six products, including the combined interval table, exactly match the original program. Its ten files were read back from a separate private archive. [Final executable check](ORIGINAL-FINAL-SMOKE.json)
