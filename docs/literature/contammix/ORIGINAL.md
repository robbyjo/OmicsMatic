# Original contamMix for human mitochondrial reads

P045 used contamMix and the Green method to estimate mitochondrial contamination in ancient southern African DNA. P071 compared ancient mitochondrial fragments with the individual consensus and present-day human sequences. It retained mapping quality ≥30, ignored five positions at each fragment end, and used a 5% contamination threshold. Neither indexed methods passage specifies a software version. The two tags below are reproducible runtime choices. [P045](https://doi.org/10.1038/s41586-025-09811-4) · [P071](https://doi.org/10.1038/s41586-025-09799-x) · [250-paper source audit](SOURCE-ROLES.json)

## Install and run

On Linux select a compatible R and Rscript on PATH. The sources build with R 4.4.3, R development headers, a C++ compiler and make. Install R packages coda and getopt in an accessible R library. The installer uses curl, tar and sha256sum. The counter uses Perl. No administrator privileges are needed.

```sh
sh tools/literature/contammix/install_runtime.sh 1.0-11 "$HOME/.local/share/omicsmatic/contammix/1.0-11"
export OMICSMATIC_CONTAMMIX_RUNTIME="$HOME/.local/share/omicsmatic/contammix/1.0-11"
java -jar omicsmatic.jar contammix original --bam mitochondrial.bam --alignment aligned.fa \
    --min-mapq 30 --min-baseq 30 --trim-bases 5 --seed 1 --out new-results
java -jar omicsmatic.jar contammix original --mn new-results/counts.mn --seed 1 --out new-from-counts
```

Supply reads aligned to the ancient individual's mitochondrial consensus and a multiple alignment of that consensus and candidate genomes. Perl locates the focal sequence by SAM reference name and moves it to prototype zero. Use `--consensus FASTA_ID` for an alternate name only when both identifiers have the same sequence and coordinates. Eligible reads must map to one contig. A whole-genome header is accepted. Use `--contig chrM` to select the mitochondrial records from a multi-contig file. Selecting those records still requires verifying that their coordinates match the sample consensus. The adapter supports source CIGAR operations S, M, I and D as well as coordinate-neutral H and P. It rejects other CIGAR operators that would silently shift coordinates in the original parser.

The Perl counter reports two integers per informative read and prototype, M matches and N mismatches. Invariant positions supply an error-rate estimate rounded to four decimal places. The original R loader floors zero error to 0.000001. The source computes likelihoods as (1−error)^M × error^N and samples source assignments and mixture proportions under a symmetric Dirichlet prior. [Counter](https://github.com/plfjohnson/contamMix/blob/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b/exec/sam2mn.pl) · [Input model](https://github.com/plfjohnson/contamMix/blob/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b/R/load.R) · [Sampler](https://github.com/plfjohnson/contamMix/blob/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b/R/runChains.R)

Defaults are 50,000 iterations, three chains, alpha 0.1, one thread and seed 1. One thread uses the serial R random stream. Multiple threads use a seeded L'Ecuyer-CMRG stream for parallel execution. The original summary chooses a burn-in across chains, then reports the first chain's density mode and 2.5% and 97.5% quantiles of the authentic fraction. The contamination fraction equals one minus the authentic fraction, with the interval endpoints reversed. The Gelman–Rubin diagnostic uses the source's coda settings. [Output method](https://github.com/plfjohnson/contamMix/blob/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b/R/output.R) · [Original method paper](https://doi.org/10.1016/j.cub.2013.02.044)

`summary.tsv` contains both fractions and interval endpoints. `original-summary.tsv` preserves the upstream print precision. `trace.tsv` records log likelihood and authentic fraction at every iteration of each chain. BAM/SAM mode writes `counts.mn`. Use `--figure true` for original diagnostic plots. Keep outputs with study read identifiers or individual estimates in private storage.

**Warnings and errors.** Read `WARNINGS.md`, `analysis-status.json` and the counter and estimator logs. Missing dependencies produce exit 3 and restore instructions. If compilation under R 4.6 reports missing `STRING_PTR`, select a compatible R such as 4.4.3. For a checksum mismatch, reinstall in a fresh directory. Invalid data, no informative reads, estimated error above 0.15, unsupported CIGAR or a failed estimator yield exit 2. Verify the consensus, panel, read filters and error footer, then retry in a new output directory. A single chain cannot assess between-chain convergence. For a Gelman–Rubin diagnostic above 1.1, increase the iteration count and inspect the traces before reporting an estimate.

## Pinned releases

| Tag | Source archive SHA-256 | Commit |
| --- | --- | --- |
| v1.0-10 | `6e73ab0e4bac76dc852429899311b6e74eed0f586a6c8df362c0731a0cd020f1` | [1aaa48d](https://github.com/plfjohnson/contamMix/tree/1aaa48d26d3b8382b72c856091f7da4292e04c0f) |
| v1.0-11 | `8fb3b2c84827e9697abb75e2fc71ffec82031db59514879d35b62257365a10f5` | [46c2b9c](https://github.com/plfjohnson/contamMix/tree/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b) |

Both R packages declare version 1.0-10 and GPL-3. The counting, loading, sampler and output implementations are byte-identical. The v1.0-10 driver also forces the detected CPU count. A single chain yields a serial direct comparison in that version. Under R 4.4.3 the v1.0-10 command driver prints the entire fitted object even with its tabular flag. This can include read identifiers and per-read counts. The v1.0-11 driver calls the tabular method explicitly. The adapter calls the source print method directly in both versions. The installer records the tag, commit, Rscript, dependency paths and installed package hashes. [Original license](https://github.com/plfjohnson/contamMix/blob/46c2b9c9fa82c2507f2b084f0b37d862a0825f4b/LICENSE)

## Restore the 311-genome panel

MIA's `misc/mt311.fa` at commit 5a7fb5afad735da7b8297381648049985c599874 contains 311 FASTA records and 5,347,762 bytes. The GCS object generation is 1796832516786555, CRC32C `nqqTjg==` and MD5 `FUnt1Hq2gJQZXT49jRn/Hg==`. The SHA-256 below matched the source file and the complete generation-specific GCS readback. The Git blob is `e7f8374647ffe34a058a4daff975a04a0685da65`. Align the study consensus with these comparison genomes before counting. [MIA panel](https://github.com/mpieva/mapping-iterative-assembler/blob/5a7fb5afad735da7b8297381648049985c599874/misc/mt311.fa)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/contammix/mia-5a7fb5afad735da7b8297381648049985c599874/mt311.fa#1796832516786555' mt311.fa
echo 'd606dd8a817b63f5630faeb743a79dd363b54f50d9887115045eb3e9a3d2eced  mt311.fa' | sha256sum -c -
```

## Packaged checks

On a generated 25-read alignment, both qualified source tags produced identical count bytes, source-formatted summaries and all 768 matched serial trace rows across the two runs. The precomputed-counts path reproduced the BAM/SAM-path results. Empty input failed with an explicit warning and no estimate. [Direct source comparator](ORIGINAL-COMPARISON.json)

The packaged v1.0-11 adapter also processed a public-derived P045 mitochondrial BAM against its consensus and the 311 comparison genomes. Its counts matched the direct Perl counts byte for byte. The 64-iteration, two-chain engineering control produced 128 trace records. Individual measurements and diagnostics are retained privately. [P045 original control](P045-ORIGINAL-CONTROL.json)
