# Original FitHiChIP contact regression

`fit-hichip call-original` runs FitHiChIP’s coverage-bias regression on observed cis contacts and a supplied peak set. The four foregrounds test peak–peak, peak–nonpeak, peak–all and all–all contacts. Selecting type 5 requests all four fits. The original computes distance-dependent expected contact counts, binomial significance, adjusted q values and, when requested, nearby-contact components. [Upstream methods](https://doi.org/10.1038/s41467-019-11950-y)

## Reproduce the published model settings

P013 supplied 1-kb Micro-C MCOOL matrices and MACS2 broadPeak intervals, used all four foregrounds, a loose background and a coverage bias correction, tested separations from 1 kb through 2 Mb, and merged significant contacts at FDR 0.01. The paper specifies parameters and leaves the exact source revision open. `publication-era` selects the April 17, 2024 revision that handles MCOOL groups. The historical December 2022 tag 11.0 supports single-resolution COOL and binned contacts. [Study](https://doi.org/10.1038/s41586-024-08333-9) · [2024 upstream source](https://github.com/ay-lab/FitHiChIP/tree/0ea1ac21be870908c672316ffbb630189dc6fae2) · [11.0 source](https://github.com/ay-lab/FitHiChIP/tree/d12860422a1e3bc9965220b1c7de78b0c88f7fa3)

```bash
java -jar omicsmatic.jar fit-hichip call-original \
  --map sample.mcool --peaks sample.broadPeak --chrom-sizes mm9.chrom.sizes \
  --source-dir "$prefix/source" --bin-dir "$prefix/bin" --r-library "$prefix/r-library" \
  --release publication-era --resolution 1000 --min-distance 1000 --max-distance 2000000 \
  --interaction-type 5 --background loose --fdr 0.01 --merge 1 --out calls
```

Supply a fresh output directory. A binned BEDPE count table may be supplied using `--contacts` in place of `--map`. Its first seven columns are chromosome, start, end for each contact anchor followed by observed integer contact count. Each positive cis interval must match the selected bin width with its final bin clipped to the chromosome length. BED coordinates are zero-based, end-exclusive. Inputs must use matching genome assembly and chromosome names. Strict background is available for peak–all (`--interaction-type 3`) or all four (`5`).

`products.tsv` identifies original full and significant result tables per foreground, observed finite p/q counts and optional merged tables. In the original 25-column regression tables, `cc` is observed contacts, `exp_cc_Bias` the adjusted expected count, `P-Value_Bias` the binomial tail probability and `Q-Value_Bias` its adjusted q value. Selection is strictly q below the cutoff. For a cutoff written with an exponent, the adapter supplies an equivalent plain decimal to the original shell and verifies its retained count and every retained q numerically. The original `awk` comparison can select thousands of ineligible contacts when passed an exponent literally. The manifest includes input SHA-256 values. `source.json` includes the release, verified runtime tree, configuration and R dependency versions.

## Install on Linux

The original scripts are MIT-licensed. The installer uses no administrative privileges. The tagged original archive and optional checked UCSC schema can be supplied locally with `--source-archive` and `--interact-schema`. A source-only restoration uses `--source-only`; provide existing compatible applications through `--bin-dir` and an R library through `--r-library` when running the CLI. [Upstream license](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/LICENSE)

```bash
prefix="$HOME/fithichip-publication-era"
python3 tools/literature/fithichip/install_original.py \
  --release publication-era --prefix "$prefix" \
  --micromamba /path/to/micromamba --install-r
```

The x86-64 Linux lock pins 217 conda artifacts including Cooler 0.9.3, NumPy 1.26.4, NetworkX 2.8.8, MACS2 2.2.9.1, and UCSC bedToBigBed. Provide Bash, core Unix tools including awk and bc, R/Rscript, bedtools, samtools, bgzip and tabix on PATH. Existing valid R packages are reused. When missing, the setup installs CRAN/Bioconductor prerequisites into the private prefix. The private installer passed both a source-only 11.0 restoration and the complete publication-era installation with the 217-package lock and R setup. The latter installed fdrtool and rebuilt ragg, then rendered an R graphics probe. [Installer versions and recovery](ORIGINAL-INSTALLER.json) On Ubuntu x86-64 with R 4.5 or newer, the installer uses the checksum-pinned original Ubuntu binary of fdrtool 1.2.17 because that release’s CRAN C source uses an allocator macro removed by R. A missing or incompatible ragg graphics device requires a working compiler and font/image development libraries to rebuild it. The scripts' mandatory HiC-Pro availability check uses its authentic launcher. Inputs in these operations are already binned, so alignment and generation of valid pairs occur upstream. [fdrtool](https://cran.r-project.org/package=fdrtool) · [HiC-Pro](https://github.com/nservant/HiC-Pro/tree/de77ff9cc9dd927989e661f74454aeac24a61791)

## Original human chromosome 1 benchmark

The upstream authors supply human hg19 valid pairs, peak calls and chromosome sizes. The example contains 3,087,508 valid read pairs. At 5-kb resolution, 229,793 chr1 cis pairs occupy 161,349 pixels across 49,851 bins. The matching chr1 file contains 4,175 measured peaks. With the 20-kb–2-Mb distance range, loose background and FDR 0.01, both released source trees produced the following results.

| Foreground | Tested with finite p and q | Significant | Merged representatives |
| --- | ---: | ---: | ---: |
| Peak–peak | 5,386 | 8 | 8 |
| Peak–nonpeak | 24,080 | 21 | 14 |
| Peak–all | 29,466 | 53 | 38 |
| All–all | 61,410 | 70 | 50 |

The four foregrounds overlap. Strict background selected six of 29,466 peak–all contacts from the same measured matrix stored in MCOOL. At FDR 0.00001, the peak–peak control selected three contacts. At FDR 0.00000000000000000001 it selected zero, compared with 5,386 spuriously returned when the original script received the literal exponent. P013 mouse cell results are documented separately. The replay script builds the three inputs from the original reference files using `prepare`, then checks raw source against the public CLI using `qualify`. Restore each immutable reference with its listed command and verify the full-file SHA-256. The compact original-source archives contain the unmodified runtime and license. The installer’s `--source-archive` option takes the full GitHub archive with its separately recorded checksum. [Complete direct and packaged comparisons](ORIGINAL-QUALIFICATION.json) · [Reference generations and checksums](ORIGINAL-REFERENCES.json) · [Replay script](../../../tools/literature/fithichip/original_qualify.py)

## Warnings and recovery

- **SKIP3** means a required input, dependency or supported original runtime is unavailable. Read `WARNINGS.md`, supply the missing item and rerun into a new directory. On Windows, use an existing Linux host for the original bash/R workflow. If tag 11.0 receives an MCOOL, select the publication-era revision or supply the correctly sized single-resolution COOL.
- **FAIL2** means an input is malformed, a selected Cooler group cannot be read, the source tree differs from the requested release, or the original scientific calculation failed. Inspect `WARNINGS.md` for the original diagnostic. List available groups with `cooler ls input.mcool` and check the declared resolution. If a joint type-5 request encounters a sparse-model spline error, rerun types 1, 2, 3 and 4 separately into new directories to identify the affected foregrounds.
- **A successful fit with zero discoveries** writes a header-only significant table and a prominent warning when the full table contains finite estimates. A fit with no finite estimates or missing required products fails. Existing outputs are protected, and failed runs publish no partial analysis tables.
