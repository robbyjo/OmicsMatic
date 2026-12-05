# Original eCAVIAR benchmark

The packaged adapter reproduced all 36 original output files captured across four runs. Each run produced two posterior tables, two credible sets, two causal-count histograms, two likelihoods and one colocalization table. Independent parsing also verified all 240 rows of the adapter's variant summaries and all four locus summaries. The raw allele-axis mismatch control exited 2 and omitted scientific results. [Numerical comparisons and warnings](ORIGINAL-VS-PACKAGED.json)

The source example pairs Alzheimer's disease GWAS statistics from IGAP with a CARDIOGENICS ARHGEF12 eQTL on hg19 chromosome 11. Each study supplies 75 signed Z scores and a separate 75 × 75 LD matrix. The Z identifiers encode chromosome, position and two alleles. Both matrix axes lack independent variant or coded-allele labels. The direct source example uses the variant order supplied in each study's Z file. [Original paired inputs](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc/CAVIAR-C%2B%2B/sample_data) · [Exact GCS generations and restore commands](CONTROL-REFERENCE-GCS.json)

| Input and maximum causal count | Variants | GWAS set | eQTL set | Shared set | Maximum printed CLPP | Sum of original GWAS histogram |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Source, two | 75 | 42 | 71 | 39 | 0.00348811 | 0.751499 |
| Source, three | 75 | 42 | 71 | 39 | 0.00367273 | 0.000771203 |
| Both axes reversed and 15 allele signs changed, two | 75 | 44 | 71 | 41 | 0.00296153 | 0.517649 |
| Well-conditioned source subset, two | 15 | 6 | 14 | 5 | 0.00325964 | 1.000000 |

**Check the LD before interpreting the full-locus posterior.** The published GWAS matrix is symmetric and has diagonal one, yet eight eigenvalues are below −10⁻⁷ and the smallest is −0.01687. The eQTL matrix has rank 42 and a much smaller negative minimum eigenvalue of −5.78 × 10⁻⁷. The original program increases the LD diagonal in 0.01 steps until its determinant is positive. A matrix with an even number of negative eigenvalues can have a positive determinant. The CLI reports the measured eigenvalue and histogram warnings and preserves the exact original values. Recover verified LD of sufficient precision for the same study participants, variant order and coded alleles before drawing an inference from an affected locus. [Independent LD checks](POSITIVE-LD-CONTROL.json) · [Original matrix adjustment](https://github.com/fhormoz/caviar/blob/135b58baffac92b5e9b45f8db78315a9b4d713bc/CAVIAR-C%2B%2B/Util.cpp)

To test order and allele sensitivity, we reversed both study axes, multiplied every fifth Z score by −1 in each study, swapped the corresponding annotated allele pair, and applied the same sign to the corresponding LD row and column. The changed GWAS results appeared in direct eCAVIAR and were reproduced by the adapter. The study-specific causal sets above use a cumulative threshold of 0.95. The reported maximum is the largest of the per-variant CLPP values. P181's credible-set sum of supplied SuSiE inclusion-probability products is a separate operation. [Native P181 calculation](../../credible-set-clpp.md)

## Independent calibration

A separate control accepted variants in their original order only while both resulting LD matrices retained a minimum eigenvalue of at least 0.05. Fifteen variants qualified. We enumerated all 121 configurations with zero, one or two causal variants, applying the original prior of 0.01 and noncentrality parameter of 5.7. A determinant-lemma likelihood computation gave the same GWAS and eQTL credible sets as eCAVIAR. Maximum absolute error was 5.21 × 10⁻⁹ for raw CLPP and 5.53 × 10⁻⁷ for normalized sharing probabilities. The original output uses six significant digits. [Subset selection, eigenvalues and all numerical checks](POSITIVE-LD-CONTROL.json)

## Runtime and replay

The unmodified source built with GNU C++11, G++ 13.3, the repository’s bundled Armadillo 6.600.5, GSL 2.7.1 and system BLAS/LAPACK. C++11 avoids a name collision introduced by `std::data` in C++17. The upstream README identifies the license as GNU Affero GPL without a version. The executable banner prints GNU GPL v2. Both statements are recorded in the private runtime manifest. [Upstream README](https://github.com/fhormoz/caviar/blob/135b58baffac92b5e9b45f8db78315a9b4d713bc/README.md) · [Original executable source](https://github.com/fhormoz/caviar/blob/135b58baffac92b5e9b45f8db78315a9b4d713bc/CAVIAR-C%2B%2B/ecaviar.cpp) · [Exact executable, source and library hashes](ORIGINAL-RUNTIME.json)

From a checked-out copy of the project, use a fresh private work directory. The installer downloads and verifies the exact source archive, retains the upstream example tree in the work directory, and creates an installation containing `bin/eCAVIAR` and `RUNTIME.json`. Select your GSL headers and libraries and the JAR under test. The independent posterior calculation also requires NumPy. [Installer](../../../tools/literature/ecaviar/install.py) · [Original input hashes and transformation rule](ORIGINAL-INPUTS.json)

```bash
set -euo pipefail
umask 077
scripts="$PWD/tools/literature/ecaviar"
work="$(mktemp -d)"
prefix="$HOME/.local/opt/omicsmatic/ecaviar/135b58b"
python3 -B "$scripts/install.py" --work "$work" --prefix "$prefix" \
  --gsl-include /path/to/gsl/include --gsl-lib /path/to/gsl/lib
python3 -B "$scripts/original_control.py" --work "$work" --executable "$prefix/bin/eCAVIAR" --out "$work/ORIGINAL.json"
OPENBLAS_NUM_THREADS=1 python3 -B "$scripts/positive_control.py" --work "$work" \
  --executable "$prefix/bin/eCAVIAR" --out "$work/POSITIVE-LD-CONTROL.json"
python3 -B "$scripts/qualify.py" --work "$work" --jar /path/to/omicsmatic.jar \
  --executable "$prefix/bin/eCAVIAR" --out "$work/ORIGINAL-VS-PACKAGED.json"
```
