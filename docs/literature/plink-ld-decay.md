# Estimate linkage disequilibrium decay by distance

Use `plink-tools --task ld --format decay` for PLINK 1 variant-major BED/BIM/FAM files. The Java command estimates mean squared allele-count correlation (r²) for distinct markers on the same autosome. A population with more defined pairs in one bin contributes more observations to **its own** mean. Panels are never combined.

## Run a panel

Supply the maximum distance in kb and bin width in bp. Use a fresh output directory.

```sh
java -jar omicsmatic.jar plink-tools --task ld --format decay --bfile all --keep afr.keep --ld-window-kb 70 --bin-bp 1000 --out curve
```

Supply matching founder samples with `--keep` (FID and IID) and marker IDs with `--extract` (one ID per line). Both optional files are headerless. Order the BIM in chromosome blocks with nondecreasing positions. Check that the assembly, variant set, filters and sample ascertainment match the intended analysis. The command skips nonautosomal records and excludes people with recorded parents. Check the reported founder counts. Each pair uses only people with calls at both sites.

## Compare populations

Use a tab-separated file `panels.tsv` with this header and column order. The example uses public BridgePRS test panel names. Paths are relative to the list. `NA` in a **keep** or **extract** column means no selection. A panel actually named `NA` retains its name.

```text
panel	bfile	keep	extract
AFR	all	afr.keep	NA
EUR	all	eur.keep	NA
```

```sh
java -jar omicsmatic.jar plink-tools --task ld --format decay --decay-panels panels.tsv --ld-window-kb 70 --bin-bp 1000 --out figure
```

Use distinct names up to 64 characters. Start with an ASCII letter or digit and use letters, digits, underscores, periods or hyphens. Each panel can have its own BED prefix. An unavailable panel stops the whole comparison so a missing population cannot disappear silently.

## Interpret the bins

* Default `--bin-rule right` gives 1–1,000 bp, 1,001–2,000 bp and so on. `--bin-rule left` puts exact internal multiples into the next bin. Both include the exact maximum distance in the last bin, which can be shorter. `START_BP` and `END_BP` are inclusive integer limits. For one-base bins starting at 1 use the right rule.
* Distinct variants at the same position are counted in COLOCATED and excluded by default. Check the coordinates. Use `--zero-distance include` to contribute them to the first bin. This count is after any rank limit. A variant is never paired with itself.
* The physical window includes every selected marker by default. To check [PLINK 1.9's default rank limit](https://www.cog-genomics.org/plink/1.9/ld#r), add `--ld-window 10`. This retains selected rank gaps 1–9. The default PLINK table cutoff of 0.2 would bias an LD-decay curve upwards. Decay mode includes every defined value, even zero, and rejects table filters.
* Compute a mean over all defined pairs in the bin. Every such pair has weight one, regardless of chromosome or sample count. The calculation uses the same exact integer moments as [hard-call LD](plink-ld.md) and compensated summation of unrounded r². It does not estimate haplotype frequencies.

## Read the results

**Check `analysis-status.json` and `WARNINGS.md` first.** Exit 3 means a required input is unavailable. Restore the named file. Exit 2 means the analysis failed. Fix the indicated options, headers, ordering or identifiers. Retry in a fresh directory. Neither outcome publishes partial curves.

| Output | How to use it |
| --- | --- |
| `decay.tsv` | Inspect `MEAN_R2`, `SUM_R2`, `PAIRS`, `DEFINED` and `UNDEFINED` by panel and bin. `ZERO_R2` is a subset of defined pairs. `INSUFFICIENT` counts pairs with fewer than two shared calls. `CONSTANT` counts other pairs with no variation at one or both sites. `MIN_N` and `MAX_N` are shared sample counts among defined pairs. |
| `panels.tsv` | Review founders, markers, empty bins, bins with only undefined results, and peak window size. The sum of defined and undefined pairs equals all included pairs. |
| `decay.svg` | Curves use the midpoint of each physical interval. Missing values create gaps. Hover over points for means. For more than 24 panels or 5,000 total bins, use the TSV files or request a smaller plot. |
| `manifest.yaml` | Verify input hashes, selected sample and marker counts, window, rank and bin settings. |

**An empty or entirely undefined bin has mean `NA`.** Do not convert it to zero. Inspect low sample counts and constant variants before drawing inferences. The command keeps identifier checks and the active window in memory. It avoids writing all variant pairs. For very large sets, increase the heap or restrict markers. If processing chromosomes separately, combine sums and defined counts before dividing.

## Which settings correspond to P180?

The [AJHG study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/#sec2.4) reports PLINK r² without a cutoff. Its methods describe 70-kb bins. [Figure 3D](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/#fig3) describes 1,000-bp means through 70,000 bp. The example uses the figure scale. For a literal single 70-kb bin, change `--bin-bp` to `70000`. Vary the rank and boundary rules separately. The paper does not establish which of those choices were made.

[Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc3.xlsx), sheet `Modern_data`, marks 39 comparison rows for LD, with listed sample sizes totaling 625. That count cannot establish the final individual-level keep lists or all 12 plotted groups. Supply verified groups for any study replay. This command computes the curves. It does not infer group membership or reproduce the reported significance tests.

## Reproduce the numerical checks

Use the [BridgePRS 0.1 archive](https://zenodo.org/records/8385984) and PLINK 1.9.0 from the project's locked Windows profile. The [verifier](../../tools/literature/plink_ld/check_decay.py) checks both SHA-256 values. In a fresh directory it compares the direct PLINK pair IDs and displayed r² with an independent calculation from the BED bits, then checks the Java counts, means and plotted points. View the [comparison report](plink-ld-decay/RESULTS.json). Public examples are separate from the study populations.

```sh
python -B tools/literature/plink_ld/check_decay.py --java JAVA_EXE --jar JAR --plink PLINK_EXE --archive BridgePRS-0.1.zip --work NEW --out NEW.json
```
