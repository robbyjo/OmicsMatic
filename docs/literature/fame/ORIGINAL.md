# Original FAME for marginal epistasis

P242 compared sparse marginal epistasis estimates with FAst Marginal Epistasis (FAME). The authors identify source revision `cfdd03f` and report 100 random vectors for the simulations. Their supplement includes this revision's source, genotype panel and two worked examples. FAME estimates an additive variance component per annotation bin, one interaction-variance component for the focal SNP and its selected interaction bin, and a residual variance component. It reports an analytic standard error for each component. The interaction estimate can be negative. [P242 and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461027/) · [Authors’ archived code](https://doi.org/10.5281/zenodo.15733563)

## Install and run

On Linux with a C++ compiler, CMake, GNU make and Boost headers (the historical source includes `/usr/include/boost/random.hpp`), install with one of the following commands. Give each installation a new prefix.

```sh
python3 tools/literature/fame/runtime_install.py --version cfdd03f --download --prefix "$PWD/fame-p242"
python3 tools/literature/fame/runtime_install.py --version 1.0.0 --download --prefix "$PWD/fame-v1"
```

The installer verifies each archive, compiles the original CMake target using the bundled Eigen headers and runs the authors' single-bin demonstration. It records the source commit and executable SHA-256 beside the executable. GNU builds with debug information may have different executable digests across build directories. The two qualified editions share byte-identical compiled translation units, headers and CMake target. The separate May 2025 tag has its own archive identity. [Historical source](https://github.com/sriramlab/FAME/tree/cfdd03f241400ff9dc045370540204013d65fb99) · [Tagged release](https://doi.org/10.5281/zenodo.15814715)

```sh
java -jar omicsmatic.jar fame fit-original \
  --bfile study --phenotypes trait.txt --trait phenotype --variant rs10 \
  --annotation annotations.txt --gxg-bin 0 --random-vectors 100 --jackknife-blocks 10 \
  --binary "$PWD/fame-p242/GENIE_GxG" --out fit-rs10
```

Use SNP-major PLINK BED, BIM and FAM files with a shared prefix. The trait and optional `--covariates FILE` tables begin with the columns `FID IID`. The adapter matches IDs and reorders observations before writing the position-sensitive source inputs. Use `--sample-key fid` for the authors' examples, which label phenotype IDs as decimal FIDs while several FAM IIDs equal 1. Every FID must resolve uniquely. The source interprets `NA` and −9 as missing phenotypes. It mean-imputes missing entries within each supplied covariate. It uses the covariate columns as provided. Add an intercept column when your specified regression model includes one. Use `--fixed-focal true` alongside covariates for an additional standardized focal-genotype fixed effect.

The headerless annotation has exactly one assignment per BIM row and one 0/1 column per additive bin. `--gxg-bin` uses zero-based column numbering. The source removes the focal marker from its own set of interaction partners. The `--variant` ID is mapped to the source's one-based `-snp` index. The adapter preserves the full genotype background, passes the selected block and probe counts explicitly, and preserves the estimates at the precision printed by the original executable. `--jackknife-blocks` controls the source's genotype blocks. The original output labels the SE from the analytic covariance calculation. A new invocation draws new Boost probes from wall-clock seconds. For chromosome-specific LD residualization, supply the covariates required by the analysis design.

## Results and actions

| Outcome | What to do |
|---|---|
| Completed | Read `components.tsv` for ordered additive, GxG and residual estimates and SEs. Compare against `original.results.txt` and `original.log`. `manifest.yaml` records input and executable hashes, the observed phenotype count and the focal partner count. |
| SOURCE UNVERIFIED | A user-provided executable without an installer receipt runs and its observed SHA-256 is recorded. Confirm its build before attributing it to the selected edition or use the installer. Select the binary using `--binary PATH` or `FAME_BINARY`. |
| SKIP3 | Install the executable and dependencies, verify executable permission and select its matching `--version`. For a conflicting existing source receipt, restore the matching installation. |
| FAIL2 | Read `WARNINGS.md` and any retained original log or variance table. Check FID/IID keys, missing phenotype codes, BIM/annotation order and bin assignments. Use at least 27 FAM samples for the original Mailman segment calculation and 2 to the BIM row count for blocks. For numerical failures check focal variation, covariate rank and the interaction bin. Retry in a new destination. |

A fixed homozygous focal variant made the unmodified program exit successfully while printing nonfinite values for every estimate and SE. The adapter flags that fit as FAIL2 and retains the raw table for diagnosis. The source reports variance components and SEs; a derived tail probability depends on the caller's explicit hypothesis test.

## Restore archived sources

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/mvmapit/P242-v1/supplement-v0.0.2.zip#1796906811173572' supplement.zip
unzip -p supplement.zip jdstamp-sme-supplementary-38d6b5d/FAME-cfdd03f.zip > FAME-cfdd03f.zip
python3 tools/literature/fame/runtime_install.py --archive FAME-cfdd03f.zip --version cfdd03f --prefix "$PWD/fame-p242-restored"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/fame/Zenodo-15814715/FAME-v1.0.0.zip#1796915686911227' FAME-v1.0.0.zip
python3 tools/literature/fame/runtime_install.py --archive FAME-v1.0.0.zip --version 1.0.0 --prefix "$PWD/fame-tag-restored"
```

The full archive and member sizes, digests, source pins and license are in [ORIGINAL-REFERENCES.json](ORIGINAL-REFERENCES.json). The installed binaries and smoke test estimates are in [ORIGINAL-INSTALLER.json](ORIGINAL-INSTALLER.json). The comparative harness uses a process-specific test clock to compare every printed VC and SE from direct and packaged fits under the same probes. Its separate ordinary-clock run uses the upstream default. [Qualification driver](../../../tools/literature/fame/runtime_qualify.py)

All 14 controlled fits produced byte-identical original and packaged variance tables, covering 52 estimates and 52 SEs. The authored single-bin example yielded a GxG estimate of −0.00139 (SE 0.0132189). Its two-bin example yielded −0.00230333 (SE 0.00937711). These checks used identical random probes and included reordered phenotypes, adjusted models and alternate interaction bins. [Final scientific receipt](ORIGINAL-QUALIFICATION.json)
