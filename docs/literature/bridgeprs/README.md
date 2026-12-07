# BridgePRS

BridgePRS combines genome-wide summary statistics with ancestry-specific linkage disequilibrium to estimate polygenic scores. The fixed literature collection contains one application, P076 in *Nature Genetics*. P177 and P224 cite the method as background. [Paper and study comparisons](PAPERS.md) · [250-paper source audit](SOURCE-ROLES.json)

| Task | OmicsMatic command | Guide |
| --- | --- | --- |
| Fit one discovery locus | `bridgeprs fit-locus` | [Native inputs and outputs](NATIVE.md) |
| Transfer a fitted prior to one target locus | `bridgeprs transfer-locus` | [Native inputs and outputs](NATIVE.md) |
| Apply one or more deposited models to autosomal PLINK genotypes | `bridgeprs score-weights` | [Scoring, missingness and coverage](NATIVE.md#apply-deposited-weights) |
| Train, tune and validate with the original two-population Bash/R workflow | `bridgeprs run` | [Runtime and population manifest](ADAPTER.md) |

The default historical runtime is v0.1, the release the authors cite. Select the dated November 2023 revision explicitly for comparisons. The two have differences in the driver, R scripts and result schemas. The package supports both. [Original runtime pins](ORIGINAL-RUNTIME.json) · [Restorable release archives](ORIGINAL-REFERENCES.json)

## Validation

- The Java posterior calculations reproduced all 196 discovery and 187 target coefficients in chromosome 1 of the release's continuous-trait example. All 254 source precision-matrix entries agreed within 1.67 × 10⁻¹⁵. Additional hyperparameter fits exercised the largest source and target loci. [Native replay](NATIVE-LOCUS.json)
- All 51 deposited genome-wide models were applied to the available chromosome 22 genotypes of 2,504 public 1000 Genomes participants. All 127,704 model–person rows matched an independent calculation from the original VCF. Phenotype-based UK Biobank and BioMe comparisons use the authors’ published figures. [Study evidence and interpretation](PAPERS.md)
- The original and packaged workflows were compared across all 22 autosomes for the release’s continuous and binary examples. The historical code reported missing sex, two absent clump lead variants and a numeric-coercion warning. The release README specifies BEDMatrix 2.0.3; these replays used 2.0.4. See the per-run products, warning counts and held-out metrics before interpreting the examples. [Historical workflow evidence](ORIGINAL.md) · [Per-run comparisons](ORIGINAL-COMPARISON.json)
- The local package passed 14 targeted tests. Thirteen packaged diagnostic cases checked skipped and failed executions, including an upstream R failure that produced partial files. [Build record](BUILD.json) · [Diagnostic results](ADAPTER-DIAGNOSTICS.json)

**If an analysis is skipped or fails**, read `WARNINGS.md` in the specified output directory. Exit 3 identifies missing inputs or dependencies to restore. Exit 2 identifies an invalid input or execution failure to correct. The underlying error and the next step also appear on the console. [Original workflow recovery](ADAPTER.md#runtime-and-outputs) · [Native command recovery](NATIVE.md)
