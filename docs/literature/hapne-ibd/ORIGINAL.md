# Original HapNe-IBD estimation and histogram generation

HapNe-IBD estimates a recent effective population size trajectory by fitting IBD segment counts across chromosome arms. P180 used HapNe-IBD in four Armenian groups and filtered out segments shorter than 3 cM. The publication omits the software version and inference configuration. OmicsMatic qualifies PyPI release **1.20240807**, which predates the study. All 18 shipped source and region files matched the release commit and the installed wheel. [P180](https://doi.org/10.1016/j.ajhg.2024.10.022) · [HapNe method](https://doi.org/10.1038/s41467-023-43522-6) · [Release source](https://github.com/PalamaraLab/HapNe/tree/1c0d794ff6b733823a5cfce49ebdac039a0534a1) · [Runtime qualification](ORIGINAL-RUNTIME.json)

## Running original inference

```sh
java -jar omicsmatic.jar hapne-ibd original \
  --histograms cohort/HIST --sample-size 256 --build grch37 \
  --mode regularised --bootstraps 100 --seed 25180 \
  --u-min 0.03 --out cohort-fit
```

Supply all 39 chromosome-arm files named by the selected HapNe build. Each headerless TSV has a lower bound in Morgans, an upper bound in Morgans and an integer segment count. Bins must match across regions. `--sample-size` is the number of **diploid participants**. The original log calls this value “haplotypes,” but its IBD likelihood computes the number of pairs from twice the supplied count. The example sets 0.03 M, or 3 cM. The released loader defaults to 0.02 M and discards sparsely populated terminal bins according to its own rules.

The default `regularised` mode selects a smoothing prior. For an explicit growth-rate prior, use `--mode fixed --yearly-rate-growth 0.001`. `--sigma2` controls the prior grid in regularised inference. Optional `--seed` fixes both Python's and NumPy's random generators. Independent direct and packaged controls used single-threaded numerical libraries with these seeds. OmicsMatic preserves the original quantiles, smoothing and integer conversion. The historical CSV contains columns TIME, Q0.025, Q0.25, Q0.5, Q0.75 and Q0.975. The estimate is in haploid effective-population units. Source products include `original/HapNe/hapne.csv`, the complete `hapne.boot` matrix, plots and original configuration. At the default time horizon of 125 generations the source reports 100 trajectory rows, with 125 bootstrap columns in fixed mode and 124 in regularised mode.

## Creating original histogram files

```sh
java -jar omicsmatic.jar hapne-ibd original-hist \
  --segments study-arm-segments --cm-column 8 --build grch37 \
  --out allele-sharing-histograms
```

Each upstream per-arm input starts with the arm name and ends in `.ibd.gz`. Use `--cm-column 8` for standard tab-delimited hap-IBD output or `--cm-column 10` for the original FastSMC fixture. The upstream program groups segment lengths by the integer part of twice their length in cM, and retains indices 1 through 40. The published bins therefore cover lengths 0.5 cM up to, and excluding, 20.5 cM. It drops shorter and longer segments. The adapter checks compressed file integrity, stages filenames for the original Unix program, then verifies every original histogram count against its inputs.

**Exit 3 means the analysis was skipped.** Check `WARNINGS.md`, restore the matching Python runtime or all 39 arm files and rerun into a new directory. For original histogram generation, `--missing-regions empty` is appropriate only when absent shards represent genuinely measured arms with no detected segments. The default requires an input shard for every arm. **Exit 2 means the analysis failed.** Read `diagnostics/external.log`, correct malformed bins, damaged gzip input or invalid model settings, and rerun. The adapter retains diagnostic files and protects existing results. Source numerical warnings are written to `WARNINGS.md`. [Packaged error and skip checks](ORIGINAL-DIAGNOSTICS.json)

## Source qualification

The released constant-size example supplies 39 histograms and the FastSMC input for one arm. Regenerating that arm reproduced its 115,025 included segments across all 40 bins. The remaining 38 arms have no raw shards in this fixture. For inference, the complete supplied 39-arm data supported both original ten-draw test profiles. Against the simulated size of 20,000, the source's one-sided mean-error test passed for both. The mean absolute relative deviations were 5.18% for fixed inference and 4.77% for regularised inference. [Original and packaged comparisons](ORIGINAL-COMPARISON.json)

The independent full-coverage benchmark used the HapNe authors' published BigBottleneck scenario. Replicate 1 contains four truncated ten-byte gzip members. Replicate 2 supplied the lowest-numbered complete set of 39 arms, with 2,019,990 true IBD segments and 512 distinct haplotypes. The original histogram operation used cM column 7. The comparison includes both inference modes with ten bootstrap draws and a regularised run with the default 100 draws. The accuracy receipt compares the inferred trajectories with the deposited generation-specific truth, including coverage and log error. These are simulation controls. The paper-specific human cohort analysis has separate provenance. [Zenodo simulation release](https://doi.org/10.5281/zenodo.10024900) · [Truth comparisons](ORIGINAL-TRUTH.json) · [Scientific retention](ORIGINAL-RETENTION.json)

## Restoring the exact inputs

Use each versioned restore command in the reference receipt, then verify the SHA-256 values. The manifest contains the PyPI wheel, the original Git test dataset, the demographic truth, a compact 39-arm data subset and the complete publisher-checksummed simulation corpus. The retained runtime uses Python 3.12, NumPy 1.26.4 and SciPy 1.13.1. Use the pinned wheel with the provided installer and pass the resulting interpreter via `--python` or `HAPNE_PYTHON`. The default installed path is `$HOME/.local/opt/omicsmatic/hapne/1.20240807/bin/python`. [Verified GCS objects](ORIGINAL-REFERENCES.json) · [Installer](../../../tools/literature/hapne_ibd/original_install.py)

The original comparison scripts generate each model by calling the unmodified HapNe Python entrypoint directly and invoking the packaged command with the same options. The comparisons cover the scientific tables and all bootstrap draws. The simulation custody receipt identifies the private archive containing the histograms and numerical outputs from the complete changing-population benchmark. [Direct source driver](../../../tools/literature/hapne_ibd/original_direct.py) · [Replicate recovery](../../../tools/literature/hapne_ibd/original_bottleneck.py) · [Original-to-package comparator](../../../tools/literature/hapne_ibd/original_comparison.py)
