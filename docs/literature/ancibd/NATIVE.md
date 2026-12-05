# ancIBD pair detection and segment summaries

The `ancibd pair` command runs the original ancIBD 0.5 five-state hidden Markov model on two individuals from one autosome. The `ancibd summarize` command calculates the release's per-pair length and density statistics in Java. [Original 0.5 distribution](https://pypi.org/project/ancIBD/0.5/) · [Authors’ software](https://github.com/hringbauer/ancIBD)

## Detect segments

```sh
java -jar omicsmatic.jar ancibd pair --hdf5 ch3.h5 --chrom 3 --iid1 FIRST --iid2 SECOND --af-column variants/AF_ALL --python /path/to/python --out new-pair
```

Supply a local post-imputation HDF5 with `samples`, `variants/MAP` in Morgans, phased biallelic `calldata/GT` with shape markers × samples × 2, and diploid genotype probabilities `calldata/GP` with shape markers × samples × 3. Within GP the three entries correspond to the 0/0, 0/1 and 1/1 genotype probabilities. The command checks the length and ordering of the map and confirms that each requested individual has one exact ID match. If `variants/CHROM` is present, it must agree with `--chrom`. Supply the documented chromosome and phased allelic order when the file lacks relevant metadata.

The adapter calls `ancIBD.run.hapBLOCK_chroms` for the one ordered pair, using the release's `h5`, `haploid_gl`, `FiveStateScaled`, `standard` and `hapROH` models. It preserves the original genotype-probability filter, transition model and postprocessing. The default minimum segment length is 8 cM, posterior cutoff 0.99 and merge-gap cutoff 0.0075 Morgans. The default transition parameters are `--ibd-in 1 --ibd-out 10 --ibd-jump 400`. A segment's initial length must exceed the minimum before gap merging. The posterior must exceed the cutoff. Two resulting segments merge if their gap is strictly below the configured maximum.

`--af-column` defaults to `variants/AF_SAMPLE`, matching the release's file-based CLI when no external AF file is supplied. Select the actual AF field in the prepared study file. A two-dimensional AF field uses its first column. The upstream `default` setting assigns 0.5 and `in-sample` estimates AF from the selected pair. Those choices can change the result.

### Original segment columns

| Column | Meaning |
| --- | --- |
| `iid1`, `iid2`, `ch` | Ordered individual identifiers and the autosome number. |
| `Start`, `End` | Zero-based indices into the retained-marker vector. `End` is exclusive. |
| `StartM`, `EndM` | Genetic positions of the first and last included markers in Morgans. |
| `length` | Number of retained markers across the segment, calculated as `End - Start`. |
| `lengthM` | Genetic span in Morgans, calculated as `EndM - StartM`. |

The raw segment table is `results/segments.tsv`. `results/run.tsv` contains the marker and segment counts. These outputs can identify individual pairs and belong in the appropriate study location.

## Summarize segments

```sh
java -jar omicsmatic.jar ancibd summarize --segments segments.tsv.gz --min-cm 6 --snp-cm 220 --min-cms 8,12,16,20 --out summary.tsv
```

The input is a plain or gzip-compressed TSV with `iid1`, `iid2`, `length` and `lengthM`. Extra columns can carry chromosome and position information. Use literal tab-free individual IDs. Rows survive only when both `100 * lengthM > min-cm` and `length / (100 * lengthM) > snp-cm`. For each ordered pair and each user cutoff, the release performs a separate strict comparison `lengthM > cutoff / 100`. Computation retains the original order of cutoffs.

- `sum_IBD>t` gives the sum of surviving lengths exceeding threshold `t`, in cM. `n_IBD>t` counts these segments.
- `max_IBD` gives the largest qualifying length under the **first supplied cutoff**, in cM. A pair can pass the initial filters and have zero values at every requested threshold.
- Groups use the ordered IDs in the input. Reversing the IDs creates a different group. Repeated segment records each contribute. Output uses the original unsorted-by-statistic setting (`sort_col=-1`), with groups in label order. Pairs with no surviving record are absent.
- Counts are exact. Independent floating-point sum orders can differ in the last digits of a cM total.

## Warnings and required actions

Install original ancIBD 0.5 and its compatible compiled dependencies, then set `--python` or `OMICSMATIC_ANCIBD_PYTHON`. The default interpreter is `~/.local/opt/omicsmatic/ancibd/0.5/bin/python`. The adapter verifies the release and original Python modules. A missing or incompatible runtime produces `SKIP3`. If an input filename does not end in the chromosome number followed by `.h5`, the adapter creates a temporary link for the original loader. On a filesystem that disallows this, supply the properly suffixed name.

Invalid input or an upstream error produces `FAIL2`. Check `WARNINGS.md` and `ancibd.log` in the output directory before retrying at a new path. The default site cap is 2 million and the default timeout is one hour. Increase `--max-sites` or `--timeout-seconds` only when the available memory and run duration are sufficient. A completed header-only segment table means that the original caller found zero qualifying segments. Use study-specific quality, density and minimum-length filters when interpreting relatedness.

The original 0.5 caller was checked on the authors’ chromosome 3 and 20 inputs. The native segment-summary benchmark uses the complete public P078 release and compares the published Figure 3a source data. [HMM checks](ORIGINAL-PAIR.json) · [P078 study workflow](P078.md)
