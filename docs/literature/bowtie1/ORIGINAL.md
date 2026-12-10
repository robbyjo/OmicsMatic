# Bowtie 1 original index and alignment commands

P001 used Bowtie 1.3.1 for its *Caenorhabditis elegans* ribosome profiling analysis. P124 used Bowtie 1.0.0 for an ATAC-seq alignment step and separately used Bowtie 2 for guide analysis. The `bowtie1` commands call the selected original build, align and inspect executables and verify their version. The default is 1.3.1. [P001 article](https://doi.org/10.1038/s41586-025-10058-2) · [P124 article](https://doi.org/10.1038/s41588-023-01554-0) · [Bowtie 1 manual](https://bowtie-bio.sourceforge.net/manual.shtml) · [1.3.1 release](https://github.com/BenLangmead/bowtie/releases/tag/v1.3.1)

## Use an existing or private installation

```bash
python3 tools/literature/bowtie1/install_original.py --check --bin-dir /usr/bin
java -jar omicsmatic.jar bowtie1 build-original --reference transcripts.fasta.gz \
  --bin-dir /usr/bin --out transcript-index
java -jar omicsmatic.jar bowtie1 inspect-original \
  --index transcript-index/index --bin-dir /usr/bin --out inspected
```

The tested Linux system provides the three genuine executables through Ubuntu package `bowtie 1.3.1-3`. The project already pins the complete official 1.3.1 Linux x86-64 archive for its Bismark interface. To install that distribution into a new private directory, run `python3 tools/literature/bowtie1/install_original.py --prefix NEW --allow-download`, or replace `--allow-download` with `--archive /path/to/official.zip`. The helper reuses the existing file-level manifest and extraction checks. Point analysis commands to `--bin-dir NEW`. The 1.3.1 distribution includes the Artistic License 2.0. Exact archive and human-readable restoration commands for the benchmark inputs are in the reference receipt. [Existing distribution profile](../../../src/main/resources/org/jlinalg/omics/bismark/PROFILES.json) · [Installer](../../../tools/literature/bowtie1/install_original.py) · [Immutable data](ORIGINAL-REFERENCES.json)

For the historical ATAC-seq workflow, the installer builds the original 1.0.0 sources on Linux using GNU Make and a C++98-compatible GNU C++ compiler. It checks the archive size and SHA-256, compiles the three programs, probes their versions, and publishes them together in the requested new directory. The historical archive includes its own license titled “The Artistic License”. The installer preserves that file beside the executables. A local archive works offline. To fetch the pinned archive directly, replace `--archive /path/to/source.tar.gz` with `--allow-download`. [Upstream 1.0.0 source](https://github.com/BenLangmead/bowtie/tree/85fad1d77775e773611c3d16f3d1fb527c32f4b7) · [Historical installer checks](ORIGINAL-HISTORICAL-INSTALLER.json)

```bash
python3 tools/literature/bowtie1/install_original.py --version 1.0.0 \
  --prefix ./bowtie-1.0.0 --archive /path/to/source.tar.gz
python3 tools/literature/bowtie1/install_original.py --check \
  --version 1.0.0 --bin-dir ./bowtie-1.0.0
```

For a historical runtime, supply `--version 1.0.0 --bin-dir DIR` explicitly to each operation. The original 1.0.0 build is single-threaded and makes small indexes. Its SAM emitter has no `--no-unal` option. On 1.3.1, `--large-index` requests full-size components even for small references. A complete index has six `.ebwt` or `.ebwtl` files. Use the basename ending in `/index` as the input prefix. Repeating `--reference` preserves input reference order. Inspect writes the complete original names, parameter and reference-length table, and reconstructed FASTA.

## Align reads

```bash
java -jar omicsmatic.jar bowtie1 align-original \
  --index transcript-index/index --reads depleted.fastq.gz --format fastq \
  --mismatches 2 --report all --suppress-over 1 --try-hard --best --strata \
  --strand forward --no-unaligned-sam --unaligned --suppressed --out transcript-calls
```

The P001 transcript flags in the released record correspond to `-y -a -m 1 -v 2 --norc --best --strata`. The paper aligned to coding sequences with 21 flanking nucleotides on both sides. The original rRNA alignment settings were unavailable. The earlier project reconstruction used an explicit 2-mismatch rRNA choice. For rRNA removal, align first with `--report 1 --mismatches 2 --unaligned`, then pass the resulting `unaligned.fastq` to transcript alignment. [Existing study methods and sources](../ribowaltz/PAPERS.md)

- `--mismatches N` applies `-v` across the full read and ignores qualities when evaluating the mismatch allowance. Seed mode uses `--seed-mismatches N`, `--seed-length L` and `--max-quality-sum E` for `-n`, `-l` and `-e`. When unspecified, the original seed-mode defaults apply.
- `--report K` requests up to K alignments, and `--report all` requests `-a`. `--best --strata` confines reported hits to the best stratum. `--suppress-over N` requests `-m` to suppress all hits above the limit. `--sample-over N --best` requests `-M`, selecting an original zero-MAPQ hit when over the limit. `--seed` controls the original pseudo-random selection.
- `--format fastq|fasta` and optional `--quality phred33|phred64|solexa` select the supported input encoding. `--mates FILE` supplies mate 2. Additional geometry flags are `--orientation fr|rf|ff`, `--min-insert N` and `--max-insert N`. `--strand forward|reverse|both` controls the searched reference strands.
- `--unaligned`, `--suppressed` and `--aligned` save the original optional read sequences. With no `--suppressed` destination, Bowtie routes over-limit reads into the `--unaligned` file when requested. Request both to keep the streams disjoint. The source also uses the over-limit stream for sampled `-M` reads even though these can have a mapped SAM record.
- Compressed inputs are expanded in private scratch to protect neighboring files. The original wrapper can otherwise expand a compressed input beside the input FASTA/FASTQ. A verified empty FASTQ uses the authentic FASTA reader on the same empty stream, producing a real zero-count SAM header. The original 1.3.1 FASTQ parser rejects a zero-byte stream.

`alignments.sam` retains original flags, coordinates, MAPQ and optional tags. `original.log` contains the original reporting text. `summary.tsv` reports processed, aligned, unaligned, suppressed and reported template counts and reported alignments. Aligned includes suppressed templates. In paired mode one template is a read pair, and each reported pair contributes two mapped SAM records. The older 1.0.0 log excludes over-limit reads from its count of reads with a reported alignment and omits sampled hits from its final tally. `source.json` preserves the original counts alongside the normalized summary. Requested empty side files are materialized at zero bytes when the release omits them, with that action recorded in `source.json`.

## Qualification and recovery

The independent measured 1.3.1 control used the first 26 bases and matching quality values from 20,000 SRR28617924 reads and all 22 annotated Ensembl WBcel235 rRNA transcripts. At two end-to-end mismatches, best stratum and a one-hit cap, 15,075 templates aligned, 9,971 exceeded the cutoff, 5,104 had reported alignments and 4,925 failed to align. This is a bounded benchmark of the aligner. The full P001 two-stage workflow has separate study evidence. The general qualification also tests actual small and large indexes, reference inspection, paired ends, quality-dependent seed matching, sampled multimappers, FASTA and empty input. [Replay script](../../../tools/literature/bowtie1/original_qualify.py) · [Measured alignments and controls](ORIGINAL-QUALIFICATION.json) · [System and official 1.3.1 comparison](ORIGINAL-INSTALLER.json)

**SKIP3** means a required version, executable, sequence input or index is unavailable. Restore the missing input or use a complete, version-matched directory and rerun into a new output directory. **FAIL2** means invalid arguments, a partial index, malformed reads, unequal mate counts, an unsupported historical option, or a failure in the original command. `WARNINGS.md` names the affected operation and required action. Successful zero-read or over-limit runs retain scientific products and record the applicable warning.
