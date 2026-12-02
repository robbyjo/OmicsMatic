# Chromosome-wise SBayesR weights

Use `GctbSparseToolsCli` to estimate SNP weights from a prepared GWAS summary and a chromosome-specific sparse LD reference. The workflow invokes GCTB 2.05beta with the four-component mixture in the published Lifelines scoring script. It accepts a single autosome or all 22. An all-autosome request completes only after every chromosome passes verification.

```sh
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbToolsCli --bind-runtime /absolute/path/to/gctb --out /work/new-binding
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbSparseToolsCli --fit-weights /work/new-binding/runtime-binding.json /data/trait.ma /data/band_ukb_10k_hm3 all /work/new-trait-fit
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbSparseToolsCli --verify /work/new-trait-fit
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbSparseToolsCli --replay /work/new-trait-fit /work/new-binding/runtime-binding.json /work/new-replay
```

For a single chromosome, replace `all` with its number (1–22). Supply `band_chrN.ldm.sparse.info` and `band_chrN.ldm.sparse.bin` for each requested chromosome. GWAS columns are `SNP A1 A2 freq b se p N` in order. The named effects and standard errors must be available in the prepared input. GCTB receives the whole GWAS file for each chromosome and applies its own matching and filters. Java checks the input IDs, fit population, allele orientation, the original per-iteration parameter traces, and all five numeric SNP result columns against the saved posterior samples.

Read the SNP weights from `chrN/worker/weights.snpRes`. The recorded audit lists the input reference, GWAS-matched and output SNP counts for each chromosome. Use the output allele and weight together. A fresh replay requires identical scientific files. MCMC trace consistency verifies software behavior; interpreting convergence and predictive performance requires study-specific evaluation.

**The full chromosome 22 software control has five incomplete mixture counts.** In the original trace, the four group counts sum to 16,733 for 16,734 fitted SNPs at zero-based iterations 112, 2306, 3836, 4609 and 5596. All original SNP weights remain available. Use `--fit` to require exact mixture-count totals at every iteration. The strict check returns exit 2 on this control. Use `--fit-weights` when the requested result is the SNP weights. It checks every reported SNP against the native posterior calculation and writes the iterations and deficits to `RESULT-SCOPE.txt`, `WARNINGS.md` and the terminal. Exclude affected counts from parameter inference.

| Outcome | Required action |
|---|---|
| **Exit 3 — analysis skipped** | Supply the exact permitted Linux x86_64 runtime and prepared inputs. When installation or reference access is unavailable, skip the dependent analysis. Saved verification also runs on Windows. |
| **Exit 2 — failed** | Read the terminal diagnostic, `FAILURE.json` and any logs in `chrN/worker/`. Resolve malformed or duplicate data, insufficient capacity, source errors or nonfinite results. Retry into a new directory. |
| **Completed** | Require `COMPLETED.json` and a successful `--verify` for the entire requested chromosome set before using weights. |

## What P140 specifies

The authors’ archived script runs ten fields across 22 chromosomes. It names the UK Biobank 10,000-person HapMap3 banded reference, supplies mixture probabilities `0.95,0.02,0.02,0.01` and relative variances `0.0,0.01,0.1,1`, and runs 10,000 iterations with 2,000 burn-in. It requests progress every ten iterations and leaves sampling thinning and seed at the original defaults. This workflow implements that fitting step for each supplied summary. The script later calls PLINK 1.9 to score authorized cohort genotypes. [Authors’ archived code and data](https://zenodo.org/records/15584414) · [Exact fit command](https://github.com/rosacheesman/Fields_genetics/blob/7827a342759add6d4eaa9afb73246c1a0db63640/lifelines/EducFieldSbayesR.sh#L35-L49)

**Study replication requires additional inputs.** The archived code omits three scripts used to clean the GWAS, generate `.ma` inputs and concatenate the fitted weights. The released unadjusted education summary includes a Z score and sample weight, while the authors’ conversion call expects beta and SE in a cleaned file. Supply an independently justified, documented preparation or the authors’ prepared inputs. The software controls use a simulated trait. Lifelines genotypes, parental scores and individual educational outcomes are outside these controls. [Archived-source check](literature/gctb205-sparse-validation/P140-SOURCES.json)

## Restoring the public chromosome 22 control

Both LD members were read in full from the authors’ named ZIP, checked against its archive CRCs, and mirrored to the approved GCS prefix. Download each exact `uri#generation` into a new directory with its original basename and verify its SHA256 and size. The receipt records both generations and complete GCS readback. The source manifest lists archive metadata for all 22 chromosomes. The other 21 public chromosome payloads are available from the named source archive. [GCS restore receipt](literature/gctb205-sparse-validation/CHR22-GCS.json) · [Original LD archive](https://cnsgenomics.com/data/GCTB/band_ukb_10k_hm3.zip)

```sh
python3 tools/literature/gctb205/p140_control.py chr22 /data/band_ukb_10k_hm3/band_chr22.ldm.sparse /work/new-simulation.ma
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbSparseToolsCli --fit-weights /work/new-binding/runtime-binding.json /work/new-simulation.ma /data/band_ukb_10k_hm3 22 /work/new-chr22
java -cp omicsmatic-0.4.1.jar tools/literature/gctb205/CheckSparseProduct.java /data/band_ukb_10k_hm3/band_chr22.ldm.sparse /work/new-simulation.ma
```

The native Java API `GctbSparseLd.readInfo`, `validate` and `multiply` reads the original index/value streams one row at a time. Supply coefficients in the exact metadata order for an LD matrix–vector product.

The original run, Java workflow and fresh replay produced identical scientific files on the public chromosome 22 control (16,734 SNPs and 800 retained posterior samples). A separate 22-chromosome synthetic control retained 5,588 SNPs, including 1,870 reversed allele pairs. All 22 sets of six scientific files matched their independent originals and replays. Windows verified both saved runs and rejected altered final-chromosome weights and a concealed trace warning. [Linux comparisons](literature/gctb205-sparse-validation/QUALIFICATION.json) · [Windows checks](literature/gctb205-sparse-validation/WINDOWS-CHECKS.json)
