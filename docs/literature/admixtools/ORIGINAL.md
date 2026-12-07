# Original ADMIXTOOLS programs and numerical checks

The five public commands execute the original C programs. Three independently compiled source snapshots were tested on the same public inputs. In 18 runs, all 375 normalized table fields matched the direct original at its printed precision. Nine source coefficient and standard-error pairs, 30 fitted graph f2 rows, and three fitted graph files also matched. The DOT comparison strips the staged input filename from the plot caption and compares the remaining text exactly. [Comparison by version and method](ORIGINAL-COMPARISON.json)

## Select a source version

| CLI release | Original source | qp3Pop | qpDstat | qpAdm | qpWave | qpGraph |
|---|---|---:|---:|---:|---:|---:|
| `2017-06-12` | Untagged, README 4.1, `b4ca5993916c914a8f3ee6821cd7eb2354de45c0` | 412 | 712 | 634 | 400 | 6065 |
| `5.1` | Tag v5.1, `0f626321ba6bfede857dad3d33d58687be72274f` | 435 | 755 | 810 | 410 | 6450 |
| `7.0.1` | Tag v7.0.1, `3ec6835661c795cda9f118616321852fe0e47c6e` | 650 | 970 | 1201 | 1200 | 7365 |

Four consecutive upstream commits carried all four P071 program versions from June through August 2017. The June 12 snapshot provides a reproducible choice. P071 gives no binary checksum or commit. For P025, the original reporting summary's three component banners match tag 5.1. P041 names 5.1 and P180 names 7.0.1. The original classifiers and the R ADMIXTOOLS 2 implementation have separate release histories. [Source roles](SOURCE-ROLES.json) · [Original releases](https://github.com/DReichLab/AdmixTools/releases)

The original 2010 Harvard University and Broad Institute notice permits noncommercial copying when the notice is retained. Each source archive includes its original README. The protected academic installation also retains it. Check the applicable permission for your intended use before copying these programs. The distributed Java CLI invokes a separately supplied upstream binary. Ubuntu library packages carry their component notices. [Tagged copyright notice](https://github.com/DReichLab/AdmixTools/blob/v7.0.1/README) · [Archive generations and checksums](REFERENCES.json)

## Source and paper comparisons

The three original input sets below come from the authors' public example archive. Marker and individual counts are file dimensions before each program's exclusions. SNP counts retained for each statistic appear in the original report.

| Example | Markers | Individual-file rows | Checks per program release |
|---|---:|---:|---|
| `allmap`, Human Origins | 621,038 | 836 | Two D tests, the same two quartets in f4 mode with standard errors, six admixture f3 tests |
| `qpdata`, ancient and present-day populations | 354,212 | 129 | Four qpWave rank tests, two qpAdm rank tests and the three-source Corded Ware fit |
| `sim1`, original simulated graph | 50,000 | 251 | Five labeled populations, one mixture node, ten pairwise f2 rows and fitted graph files |

The archived software example gives D = 0.0410 and 0.0402 and Z = 32.300 and 31.016 for its two Uygur quartets. All five numeric fields for each row match across the three tested releases. The six archived f3 point estimates, standard errors and Z-scores match too. All six printed SNP counts differ, by up to 39,088. The qpAdm source proportions match at 0.228, 0.140 and 0.632. The archived standard errors of 0.156, 0.089 and 0.098 compare with 0.155, 0.089 and 0.097 in the tested releases. Rank-specific differences are recorded individually. [Original archived examples](https://github.com/DReichLab/AdmixTools/tree/v7.0.1/examples) · [Release comparison](ORIGINAL-COMPARISON.json)

The source graph example and its archived log differ. The log identifies qpGraph 5011, seed 1252805837, `forcezmode: YES` and `bigiter: 6`. The released `par:sim1:gr1x` excludes those latter two settings. Its current replay with seed 101 yields a score of 298.963 versus 0.038 in the archived log, and mixture proportions 0.292/0.708 versus 0.291/0.709. Both use 48,472 markers and 250 individuals after selection. The older score and the current fitted files are recorded separately. [Archived graph output](https://github.com/DReichLab/AdmixTools/blob/v7.0.1/examples/gr1x%3Alog) · [Released graph and parameter file](https://github.com/DReichLab/AdmixTools/tree/v7.0.1/examples.qpGraph)

Patterson et al. Table 5 gives two independently ascertained Human Origins Z scores for each of 29 published population triples. We used the unmodified Han panel 2 (78,253 markers) and San panel 4 (163,313 markers), their exact population labels and qp3Pop 650. Source labels for four published groups were mapped explicitly. All 58 statistics agreed between direct qp3Pop and the packaged command. All retained the published sign. At the reporting threshold Z < −4, 28/29 San and 25/29 Han scores agreed with the paper. None reproduced the printed Z to two decimals. Maximum absolute differences were 8.379 (San) and 6.947 (Han). The paper gives discovery-panel sample exclusions and population counts. All 53 counts and 828 total human participants match the archived individual file after combining the ten discovery labels for that count only. Eight other records are reference or outgroup entries. The calculation keeps the released independent discovery labels throughout. The cause of the remaining Z differences is unresolved. [Primary article, Tables 3 and 5](https://doi.org/10.1534/genetics.112.145037) · [Paper comparisons and denominators](ORIGINAL-COMPARISON.json)

Table 3 used the Illumina HGDP dataset. The distributed `allmap` dataset uses Human Origins. It supported the same negative direction in the four published Uygur tests. The source estimates and their Z scores for both datasets are recorded explicitly. The catalog records study-specific evidence separately. [Author-hosted article and supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2012_Patterson_AncientAdmixture_Genetics.pdf)

## Restore and rerun

The protected academic host installs each release under `~/.local/opt/omicsmatic/admixtools/<release>/bin/`. The programs were built with GCC 13.3.0, glibc 2.39, GSL 2.7.1 and OpenBLAS 0.3.26 on x86-64 Ubuntu 24.04. The release-specific binary SHA-256 values are in the comparison receipt. Different compilers, debug paths or linkers can change binary digests. Use the original release and check the binary banner for each program. [Pinned inputs](REFERENCES.json) · [Command guide](README.md)

1. Restore each `files` entry from its `uri#generation` using `gcloud storage cp` and verify its SHA-256. The four original archives include the two tagged releases, the dated 2017 snapshot, and the authors' example data. The remaining five are unmodified distribution packages used for the private build. Restore the article PDF from its independently hashed source URL in the reference receipt.
2. Unpack the three released sources separately, with one top-level component stripped. Unpack `examples.tar.gz` into a private directory. Keep `data/{allmap,qpdata,sim1,panel2,panel4}.{geno,snp,ind}` and the included Patterson supplementary PDF. Use the v7.0.1 source directory for the original `examples/` lists and `examples.qpGraph/gr1x`.
3. On the Debian/Ubuntu x86-64 ABI recorded above, use the source README and its `src/Makefile`. Install the distribution development and runtime packages or unpack them to a user-owned prefix with `dpkg-deb -x`. Preserve each original notice. The exact tested compile flags for all three snapshots are in the build instructions below.
4. With Python 3.11 or later and pypdf 5.9.0 in a private environment, run the commands below. Supply empty/new output directories. Examples are independent of the primary catalog study datasets.

```bash
studytools=tools/literature/admixtools
runtime="$HOME/.local/opt/omicsmatic/admixtools"
producer_sha=a71e75bd692495a2ee708cab0b0015f80be5cdbd97d8e029924261d3487c1ff3
python3 "$studytools/original_runs.py" --data "$DATA" --source "$SOURCE_701" --runtime "$runtime" --out direct
python3 "$studytools/original_runs.py" --data "$DATA" --source "$SOURCE_701" --runtime "$runtime" --out packaged --jar "$PRODUCER" --sha256 "$producer_sha"
python3 "$studytools/original_table5.py" --pdf "$PAPER_PDF" --runtime "$runtime/7.0.1/bin" --data "$DATA" --out paper-direct
python3 "$studytools/original_table5.py" --pdf "$PAPER_PDF" --runtime "$runtime/7.0.1/bin" --data "$DATA" --out paper-packaged --jar "$PRODUCER" --sha256 "$producer_sha"
python3 "$studytools/original_compare.py" --source "$SOURCE_701" --data "$DATA" --runtime "$runtime" --jar "$PRODUCER" --direct direct --packaged packaged --paper-direct paper-direct --paper-packaged paper-packaged --out comparison.json
```

From each newly unpacked source's `src` directory, set `dev` to the `usr` subdirectory of the private Ubuntu package extraction. Use `lib="$dev/lib/x86_64-linux-gnu"` and `inc="-I$dev/include -I$dev/include/x86_64-linux-gnu/openblas-pthread"`. The source Makefiles require the current shell's `PWD` to point at that same `src` directory.

```bash
lib="$dev/lib/x86_64-linux-gnu"
inc="-I$dev/include -I$dev/include/x86_64-linux-gnu/openblas-pthread"
link="-Wl,--disable-new-dtags,-rpath,$lib:$lib/openblas-pthread -L$lib -L$lib/openblas-pthread"
mkdir -p admixtables
# Tagged releases 5.1 and 7.0.1
make -j6 CFLAGS="-O2 -fcommon $inc" LDFLAGS="$link" LDLIBS="-llapack" qpDstat qp3Pop qpAdm qpWave qpGraph
# Use this invocation instead for the June 2017 snapshot.
make -j6 CFLAGS="-c -O2 -fcommon -I. -Inicksrc -Iadmixinclude $inc" DEBUG_OPTIONS="-Wl,--no-as-needed $link" QCC="-lgsl -lopenblas -llapack -lgfortran -lm" qpDstat qp3Pop qpAdm qpWave qpGraph
```

Place the five resulting programs under the chosen per-release `bin` directory. Keep the source README and the runtime shared libraries at their recorded paths. The runner fixes `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and `LC_ALL=C`. Seed 101 is explicit for qpAdm and qpGraph; the other commands use the original deterministic settings.
