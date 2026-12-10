# Original BAMscale END-seq tracks

P011 names BAMscale for making reads-per-million coverage tracks from END-seq alignments. The paper does not specify its BAMscale version, bin width, exact flags or normalization denominator. This command runs the original NCBI v0.0.9 executable. The separately archived study pipeline provides additional evidence about the authors’ strand conventions and filtering. [P011](https://doi.org/10.1038/s41586-026-11048-8) · [Pinned BAMscale source](https://github.com/ncbi/BAMscale/tree/faf0bf4af6804f2332c7c1fc58a291faa383bfc8)

## Run

```sh
java -jar omicsmatic.jar bamscale endseq-original \
  --bamscale /path/to/BAMscale --bam donor.sorted.bam --binsize 20 \
  --normalization rpm --rpm-denominator 10245000 --out tracks
```

The example count is illustrative. For a filtered or regional BAM, supply the count from the full library you intend to normalize. Without an override the command adds the mapped counts in the adjacent BAI across all reference sequences. This counts indexed alignments regardless of duplicate flag or the requested mapping-quality filter. The command supplies a single custom factor of 1,000,000 divided by that count to both strands and records it in the manifest. Genome normalization selects the upstream release's strand-specific genome scaling. Unit scaling calls the original with a custom factor of one.

Pass a coordinate-sorted binary BAM and its adjacent `.bam.bai` or `.bai`. The release defaults to MAPQ 0, removes marked duplicate reads, auto-detects the library type and uses 20 bp bins. Supported options include `--mapq`, `--keep-duplicates true`, `--libtype auto|single|paired`, `--threads`, and `--timeout-seconds`. BAMscale averages per-base coverage in bins. In single-end mode its positive track receives SAM reverse-strand reads. The terminal complete bin and partial tail are omitted by the original writer. A nonempty 25-bin block can contain stored zero-valued intervals. The original software’s BED subtraction option affects normalization coverage and is distinct from excluding complete overlapping alignments.

| Output | Contents |
|---|---|
| `positive.bw`, `negative.bw` | Original strand-specific BigWigs in the chosen normalization |
| `log2.bw` | Original transformed coverage track; it can legitimately have no intervals |
| `upstream.log`, `version.log` | Original diagnostics and exact release banner |
| `manifest.yaml` | Source pin, input and output hashes, normalization denominator, per-strand scales and stored-base counts |
| `analysis-status.json`, `WARNINGS.md` | Completion or error; warnings are present whenever action or interpretation is needed |

## Install and recover

Use a private Linux prefix with Python 3.12, a C compiler, matching HTSlib and libBigWig development packages, libcurl, zlib, bzip2 and xz. The installer verifies the immutable source archive SHA-256, builds the unchanged C files and checks the top-level executable's v0.0.9 banner. The release’s `scale` help still prints v0.0.6. Ubuntu 24.04 users with system `libhts.so.3` and compiler dependencies can extract the needed development packages and libBigWig privately with `--ubuntu-private-deps`. Both reference archives have exact-generation restore commands. [Reference manifest](ORIGINAL-REFERENCES.json) · [Upstream license](https://github.com/ncbi/BAMscale/blob/faf0bf4af6804f2332c7c1fc58a291faa383bfc8/LICENSE)

```sh
python3 tools/literature/bamscale/runtime_install.py \
  --archive BAMscale-faf0bf4.tar.gz --prefix "$PWD/bamscale-0.0.9" --ubuntu-private-deps
export BAMSCALE_EXECUTABLE="$PWD/bamscale-0.0.9/BAMscale"
```

**SKIP3** means a required file, index or original executable is unavailable. Restore the BAM, run `samtools index donor.sorted.bam`, or install and pass the requested release. **FAIL2** means an option was invalid, the BAM or BAI was unusable, execution failed, or a track was incomplete. Read `WARNINGS.md` and `upstream.log`, correct the cause and choose a new output directory.

**The optional original `endseqr` display mode crashed with SIGSEGV on a valid BAM and left a truncated file.** The adapter reports FAIL2 for `--negative-reverse true`. Run the normal unsigned mode and invert the negative track in the genome browser. A completed original track with zero stored bases is retained with a warning.

## Numerical qualification

The public GM12878 control uses all 5,219 chromosome-1 alignments supplied in the dupRadar 1.36.0 source package. Their positions, CIGAR strings and flags are preserved within a 650 kb chromosome-1 dictionary. This RNA-seq example checks the coverage algorithm and software interface. It does not measure END-seq damage in P011. With an indexed mapped-read count of 5,219, the original reports a factor of 191.607590 for each strand. At 20 bp it writes 1,300 positive intervals, 325 negative intervals and 25 log2 intervals. For the eight-read synthetic fixture the RPM factor is 125,000, the largest positive bin is 250,000 and the original log2 BigWig has zero intervals.

All 15 packaged BigWigs matched the direct release byte-for-byte across five comparisons. Four failure controls retained actionable warnings and withheld partial files. The installer was exercised from the pinned archive with private Ubuntu dependencies. [Comparison results](ORIGINAL-QUALIFICATION.json) · [Installer results](ORIGINAL-INSTALLER.json)

Replay the measured and synthetic direct-versus-packaged comparisons on Linux with samtools, Java and Python with pyBigWig 0.3.25 and NumPy 1.26.4. [Comparison script](../../../tools/literature/bamscale/runtime_qualify.py)

```sh
python3 tools/literature/bamscale/runtime_qualify.py \
  --bamscale "$BAMSCALE_EXECUTABLE" --jar /path/to/omicsmatic.jar \
  --dupradar dupRadar_1.36.0.tar.gz --work "$PWD/bamscale-comparison"
```
