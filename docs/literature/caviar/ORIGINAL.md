# Original single-trait CAVIAR qualification

The paper-cited CAVIAR 2.0 series, the historical executable suggested by the analysis-directory date, and CAVIAR 2.2 were each compiled from original single-trait C++ source. Of 23 direct fits on public human locus inputs, 21 produced reportable results. Two multi-causal fits on the same Alzheimer’s disease GWAS input failed scientific checks. The one-causal probabilities and credible sets agreed between versions 1.0 and 2.0 for all 250 variant observations across three loci. [Original fits](ORIGINAL-DIRECT.json) · [Independent checks](ORIGINAL-SCIENCE.json)

Twenty packaged comparisons exercised both 2.x releases. Eighteen produced reportable outputs, and the package emitted a prominent failure status for each of the two unreportable models. The 70 comparable original science files and all four available raw diagnostic files were byte-identical to direct execution. All 2,316 exported posterior and histogram numbers matched the original printed values exactly. The historical 1.0 analyses were direct-source sensitivities. [Packaged comparison](ORIGINAL-COMPARISON.json)

## Which version does P104 identify?

P104 names version **2.0.0**. Its public analysis code names an installation directory dated **2017-04-06**. The repository has no release tag for that designation. The first source commit whose help output and executable banner both say 2.0 appeared in August 2017. A dated directory can persist across software upgrades. The authors' exact executable remains unidentified. [P104 source review](PAPERS.md) · [Source commits and installed runtime fingerprints](ORIGINAL-RUNTIME.json)

| Source exercised | Provenance | Fixed NCP setting | Posterior file |
|---|---|---:|---|
| 1.0, date sensitivity | Last upstream commit before 2017-04-06. Banner dated 28 September 2016. [5231bb1](https://github.com/fhormoz/caviar/tree/5231bb1cf30669f3d6eb2d9a5dc5084fdcca07d0) | 5.7 | Three columns, no header |
| 2.0, primary | Earliest matching 2.0 help output and execution banner, dated 1 August 2017. [3c97144](https://github.com/fhormoz/caviar/tree/3c97144cca75291557b9baa41639a8204dbd79f9) | 5.7 | Three columns, no header |
| 2.2, later comparison | Latest upstream source, with 2.2 execution banner dated 10 April 2018. [135b58b](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc) | 5.2 | Same three columns with a header |

The August 7 change added column names within the 2.0 series. A later commit still printed 2.0 for `-v` while its execution banner reported 2.1 and the driver used 5.2. For this reason the runtime receipt identifies the compiled artifact, driver commit, help and execution-banner values. The repositories' README files say GNU Affero GPL without specifying a version. The original program banners say GNU GPL v2. Each release was built privately from its unmodified sources with the bundled Armadillo 6.600.5 headers, GSL 2.7.1 and Linux BLAS/LAPACK. [Header addition](https://github.com/fhormoz/caviar/commit/c6aa70f946c5081ce0dfe96a57b3df1dba810a93) · [Transitional 2.1 driver](https://github.com/fhormoz/caviar/commit/9e2fc5691ba100bf5dfa6f98815a0fc60a3c83cd) · [Runtime restoration](../../../tools/literature/caviar/original_runtime.py)

## Original human-locus results

The 100 DDB1 Z scores and their signed LD matrix come from the author distribution. The later source also includes 75 IGAP Alzheimer’s GWAS Z scores and 75 CARDIOGENICS ARHGEF12 monocyte eQTL Z scores, with a separate signed LD matrix for each. Each CAVIAR run used a single trait. It calculated normalized weights for credible-set construction and marginal probabilities of variant inclusion, which are distinct output columns. The table uses the original 2.0 results with `rho=0.95` and `gamma=0.01`. [Source data files and checksums](ORIGINAL-DIRECT.json) · [Upstream sample data](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc/CAVIAR-C%2B%2B/sample_data)

| Locus | Maximum causal variants | Selected / input variants | Highest printed marginal probability |
|---|---:|---:|---:|
| DDB1 | 1 | 26 / 100 | 0.341090 |
| DDB1 | 2 | 2 / 100 | 1.000000 |
| IGAP GWAS | 1 | 1 / 75 | 0.986990 |
| IGAP GWAS | 2 | Unreportable | Source singular-matrix error |
| CARDIOGENICS monocyte eQTL | 1 | 71 / 75 | 0.00821586 |
| CARDIOGENICS monocyte eQTL | 2 | 71 / 75 | 0.0105587 |

An independent NIH Biowulf example reports the two-causal DDB1 calculation. The 2.0 build reproduced the 100 variants, 5,051 enumerated configurations, selected indices 56 and 53, and both printed cumulative selection probabilities. **The absolute total likelihood differed.** NIH printed 4.552733 × 10⁴⁸, and this build printed 1.221668 × 10⁵⁴. The public NIH example does not give the compiler, linked libraries or executable checksum needed to resolve this discrepancy. [NIH Biowulf example](https://hpc.nih.gov/apps/caviar.html) · [Independent comparison](ORIGINAL-SCIENCE.json)

A separate three-causal analysis used the first 20 public monocyte variants, `gamma=0.1` and `rho=0.8`. Reversing the input order and simultaneously reversing signed Z and the corresponding LD rows and columns for every fifth variant reproduced all 40 normalized weights and inclusion probabilities exactly per release. Both 2.x releases also returned a result on a naturally perfectly correlated two-variant subset. The full 75-variant monocyte input contains 109 perfectly correlated pairs. These comparisons admit source behavior on those specific matrices. [Sign, order and source checks](ORIGINAL-SCIENCE.json)

## Warnings that affect interpretation

- **P104's released LD converter writes a header and variant IDs beside rows.** The original numerical importers did not reconstruct a labelled two-variant matrix. Versions 1.0 and 2.0 imported zero coefficients. Version 2.2 read eight entries, including extra zeroes. All three retrieved the four expected coefficients from a numeric matrix. Verify LD identifiers, allele orientation and both axes before producing a headerless signed numeric matrix with a final newline. The bounded control calls only the original input-reader functions. [Original reader results](ORIGINAL-READER.json)
- **The IGAP two-causal fit was unreportable in both 2.x sources.** The 2.0 calculation stopped during singular matrix inversion. Version 2.2 exited successfully but its causal-count probabilities summed to approximately 0.75195 and their expected count disagreed with the summed marginal probabilities. Keep the input and both failed outcomes. A different LD reference or numerical model changes the analysis and needs separate validation. [Version-specific findings](ORIGINAL-DIRECT.json)
- **P104's signal-selection criterion changes eligibility.** The public full monocyte example has a maximum absolute Z of 1.66234, below the P104 threshold of 2. Its reportable controls in this guide use the standard profile. Applying the P104 threshold skips this locus. [P104 evidence](PAPERS.md)

## Restore and replay

Three original source distributions containing the measured locus inputs were archived by immutable GCS generation. Their 1,588,168 bytes were each read back and verified by SHA-256. The private scientific archive contains 68 members covering original PIPs, credible sets, histograms, raw result categories and the relevant version/trait statuses. The original failed outputs have their own status-prefixed paths in that archive. [Reference restore commands](ORIGINAL-REFERENCES.json) · [Scientific archive checksum](ORIGINAL-SCIENCE.json)

Use Linux with GNU C++11 support, Python 3.12 with requests, GSL headers and libraries, BLAS and LAPACK. Set `WORK` to a new directory, `TOOLS` to this checkout’s `tools/literature/caviar`, `REFS` to the absolute `ORIGINAL-REFERENCES.json` path, `GSL_ROOT` to the GSL development prefix, `CAVIAR_HOME` to the intended installation prefix, and `JAR` to the packaged executable. The commands use the library subdirectory `lib/x86_64-linux-gnu` tested on Ubuntu.

```sh
mkdir -p "$WORK/refs"
cd "$WORK"
python3 - "$REFS" <<'PY'
import hashlib, json, pathlib, subprocess, sys
for row in json.loads(pathlib.Path(sys.argv[1]).read_text())["files"]:
    subprocess.run(row["restore"], check=True)
    data = pathlib.Path(row["path"]).read_bytes()
    if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(row["path"])
PY
python3 "$TOOLS/original_runtime.py" --root "$WORK" --prefix "$CAVIAR_HOME" --gsl-root "$GSL_ROOT" --out runtime.json
python3 "$TOOLS/original_direct.py" --root "$WORK" --prefix "$CAVIAR_HOME" --out ORIGINAL-DIRECT.json
GSL_ROOT="$GSL_ROOT" python3 "$TOOLS/original_reader.py" --root "$WORK" --out reader.json
python3 "$TOOLS/original_science.py" --root "$WORK" --retained "$WORK/measured-results" --out science.json
python3 "$TOOLS/original_package.py" --root "$WORK" --prefix "$CAVIAR_HOME" --jar "$JAR" \
  --target "$WORK/packaged" --out comparison.json
```
