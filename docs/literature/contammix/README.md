# contamMix mitochondrial contamination estimation

Two papers in the 250-paper collection used contamMix to estimate contamination in ancient human mitochondrial DNA. It compares reads aligned to an individual's mitochondrial consensus with aligned candidate genomes. The model estimates the authentic read fraction and reports uncertainty. The corresponding contamination fraction is one minus the authentic fraction. [Paper roles](PAPERS.md) · [Fixed-corpus source audit](SOURCE-ROLES.json)

| Command | Input | Output |
| --- | --- | --- |
| `contammix counts` | Mitochondrial SAM/BAM and aligned FASTA panel | Source-compatible per-read match/mismatch table and invariant-site error estimate |
| `contammix estimate` | Precomputed match/mismatch table | Native Java Gibbs trace, authentic and contamination estimates, intervals and convergence diagnostics |
| `contammix original` | Mitochondrial SAM/BAM plus aligned FASTA, or precomputed counts | Original R/Perl results, trace and source-formatted summary from either pinned release |

For local execution, the first two commands use Java. The original operation requires the selected upstream R installation and its dependencies. The original guide includes a checksum-verified restore command for the reusable 311-genome mitochondrial panel. [Native commands and behavior](NATIVE.md) · [Original adapter, prerequisites and reference restoration](ORIGINAL.md)

**Before using an estimate**, check the sample consensus, mitochondrial read coordinates, depth, informative sites, error rate, chain diagnostics, and the actual run settings. Inspect `WARNINGS.md` for corrective action. Failed or skipped analyses have a machine-readable `analysis-status.json`. Keep individual estimates, traces and read-level files in private storage. The study guide distinguishes published observations from the validations performed on available inputs. [Study evidence](PAPERS.md) · [Independent posterior checks](POSTERIOR.md) · [Original command comparison](ORIGINAL-COMPARISON.json)
