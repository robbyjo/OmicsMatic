# Running the original ADMIXTOOLS programs

The `admixtools` command runs the original C executable for each method. Each call takes a genotype matrix, the matching ordered SNP and individual files, a study design, and an explicit source release. It writes the original report alongside tab-separated tables. Record the release and population order when comparing an analysis with a paper.

| `--release` | qpDstat | qp3Pop | qpAdm | qpWave | qpGraph | Historical use |
|---|---:|---:|---:|---:|---:|---|
| `2017-06-12` | 712 | 412 | 634 | 400 | 6065 | The Shimao study P071 names the qpDstat, qp3Pop, qpAdm and qpGraph components. This source snapshot contains all four. |
| `5.1` | 755 | 435 | 810 | 410 | 6450 | P025 lists versions 755, 435 and 810. P041 names ADMIXTOOLS 5.1. |
| `7.0.1` | 970 | 650 | 1201 | 1200 | 7365 | P180 names this release for qpDstat. |

The dated snapshot identifies the source containing the reported component versions. The deployed Linux binaries have their own hashes. These are documented in the runtime evidence, together with their build dependencies. [2017 source](https://github.com/DReichLab/AdmixTools/tree/b4ca5993916c914a8f3ee6821cd7eb2354de45c0) · [5.1 source](https://github.com/DReichLab/AdmixTools/tree/0f626321ba6bfede857dad3d33d58687be72274f) · [7.0.1 source](https://github.com/DReichLab/AdmixTools/tree/3ec6835661c795cda9f118616321852fe0e47c6e)

## Runtime and inputs

The authorized Linux installation is under `~/.local/opt/omicsmatic/admixtools/<release>/bin`. Use `--runtime-dir` for a different installation (either its root or its `bin`), `ADMIXTOOLS_BIN` for a directory default, or `--executable FILE` for a single locally installed executable. The adapter checks the original component banner, hashes the executable before and after analysis, and records both. `--binary-sha256 HEX` requires a particular complete executable digest. A local build with the right component banner and a different digest produces a provenance warning. On Windows the external executable must be a compatible native build. Linux binaries can be used on an authorized Linux host.

To restore the source, obtain the matching commit above or its generation-pinned archive listed in the reference receipt. Use the platform build recipe in the original runtime evidence. The original `README.INSTALL` calls for a C/Fortran build environment, GSL, BLAS and LAPACK. From a fresh, extracted source, run the release's documented build inside `src`, then check all executable versions with e.g. `bin/qpDstat -v`. Run from a writable build copy and preserve the copyright notice. The upstream notice permits copying for noncommercial purposes with the notice retained. [Original installation instructions](https://github.com/DReichLab/AdmixTools/blob/3ec6835661c795cda9f118616321852fe0e47c6e/README.INSTALL) · [Original notice](https://github.com/DReichLab/AdmixTools/blob/3ec6835661c795cda9f118616321852fe0e47c6e/README) · [Source archive checksums](../../../tools/literature/admixtools/reference_sources.py)

`--geno`, `--snp` and `--ind` must describe the same marker and individual order. Original EIGENSTRAT text and original PACKEDANCESTRYMAP are both exercised in the qualification. Unpack a compressed genotype file before using it. Population labels in the lists must match the individual file. Duplicate requested triples or quartets are retained with their multiplicities. Absolute paths, spaces and relative symlinks work. Each invocation stages the inputs under simple names in its own directory. The manifest records the input hashes and the original parameter keys. The geometry of a fitted graph and any individual population labels in the full reports can be research data. Keep these outputs in the relevant authorized study area.

## Commands

The following example fits the original D statistic for each ordered quartet. Use a new output directory for each run.

```sh
java -jar omicsmatic.jar admixtools qpdstat-original \
  --geno cohort.geno --snp cohort.snp --ind cohort.ind \
  --populations quartets.txt --release 5.1 --out dstat
```

| Operation | Study design | Scientific output |
|---|---|---|
| `qpdstat-original` | `--populations FILE`, four identifiers per row, preserving order | D by default, or f4 via `--f4mode true`. `--printsd true` asks the original to print the jackknife standard error. `--printssize false` suppresses the two pattern counts and used-SNP count. |
| `qp3pop-original` | `--populations FILE`, two sources followed by the target | Source f3, standard error, Z and SNP count. Set `--outgroupmode true` for the original alternate normalization on a release that reads this parameter. Component 412 lacks this mode. |
| `qpadm-original` | `--left FILE --right FILE`, one label per line in disjoint lists. The first left population is the target, and the rest are ordered candidate sources. | Rank-test rows in `results.tsv` and each source's fitted coefficient and standard error in `coefficients.tsv`. |
| `qpwave-original` | `--left FILE --right FILE`, one label per line in disjoint ordered lists | f4-rank tests, nominal tail probabilities and differences. `--maxrank N` passes the maximum rank to qpWave. |
| `qpgraph-original` | `--graph FILE` with original qpGraph node, edge and admixture declarations | Final score, degrees of freedom and nominal P value in `results.tsv`, plus original fitted `graph.txt` and `graph.dot`. |

For example, a model with a target followed by three sources in `left.txt` can be fit using:

```sh
java -jar omicsmatic.jar admixtools qpadm-original \
  --geno cohort.geno --snp cohort.snp --ind cohort.ind \
  --left left.txt --right right.txt --release 7.0.1 --allsnps true \
  --out admixture-model
```

Use `--blgsize X` for the genetic jackknife block size in Morgans, `--chrom N` to select a chromosome, `--badsnps FILE` for an original exclusion list and `--gfromp true|false` to control the original map conversion. Other method-specific switches are listed by `admixtools --help`. The authors' graph example uses `--outpop Out --blgsize 0.005 --lsqmode true --diag 0.0001`. A graph optimization can depend on its starting state. Supply `--seed N` to compare seeded optimizations. Component 7365 ignores `hires`; requesting it records a warning. Each method otherwise uses its own source defaults.

## Reading the result

`report.txt` is the original stdout. `runtime.stderr` contains original stderr. `parameters.par` records the literal parameter file for the original run. Its input names are aliases in the private run directory. For a direct rerun, restore the declared inputs to the names in that file using their recorded hashes. `results.tsv` preserves the original report's printed numerical precision. For qpAdm, the `tail` field tests the specified rank model and the coefficient file preserves the unconstrained estimate. A coefficient outside [0,1] raises an infeasibility warning. The source can clip qpDstat's printed Z at ±100 and return a missing or nonfinite value for an uninformative design. The wrapper keeps these values visible in a run that also has reportable results.

When a user suppresses qpDstat SNP counts and both the reported D (or f4) and Z round to zero, a second original call checks the counts for those quartets alone. The original can print the same zero values for a genuine balanced contrast and for an unsupported contrast with too few informative blocks. `count-audit.log` records the count-enabled original result. The requested report and columns retain their original values. Each unsupported quartet is identified in `WARNINGS.md`. If all rows are unsupported, the command returns exit 2.

- **Exit 0** indicates a complete run with at least one reportable primary statistic. Inspect `WARNINGS.md` for missing contrasts, nonfinite statistics or infeasible mixture weights. `analysis-status.json` distinguishes `completed` from `completed-with-warnings`.
- **Exit 2** indicates invalid inputs/settings, an original execution failure, an incomplete scientific report or a fully uninformative result. The run directory contains diagnostics and any original run logs. Correct the design and rerun to a new output path.
- **Exit 3** indicates missing input files, a missing/unusable executable, or a binary or version mismatch. Restore the indicated file, confirm the program's `-v` banner and retry. `--timeout-seconds N` sets an optional wall-clock limit per process.

The adapter diagnostics compare every output field on original public example genotypes. The qualification for the full source examples and paper-specific statistical comparisons documents their separate data and parameter choices. [Adapter diagnostic results](ADAPTER-DIAGNOSTICS.json)
