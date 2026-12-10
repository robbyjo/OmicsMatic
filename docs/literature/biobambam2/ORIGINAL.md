# Original biobambam2 alignment processing

P056 used biobambam2 2.0.79 for adapter clipping and duplicate marking in the **mouse GRCm38 hybridization-capture arm** of its intestinal transformation study. Submitted CRAM program headers identify the original commands. P082 separately reports release 2.0.76 for marking duplicates in human Strand-seq. Its tested command here is the original `bammarkduplicates` executable. P146 names biobambam without specifying an edition. [P056](https://doi.org/10.1038/s41586-025-09762-w) · [P082](https://doi.org/10.1038/s41588-024-01999-x) · [P146](https://doi.org/10.1038/s41588-023-01545-1) · [Sanger project](https://www.sanger.ac.uk/tool/biobambam/)

## Runtime and inputs

The installer restores the official, unmodified Linux x86-64 distribution, verifies its archive size and SHA-256, and probes each supported program. The complete distribution provides its matching libmaus2. Upstream licenses biobambam2 under GPL version 3. The installer retains the bundled dependencies and their notices. A compatible installation on another platform can be supplied using `--bin-dir` or `BIOBAMBAM2_BIN_DIR`. Use the public release archive for the desired version, or restore a previously verified generation from the project reference storage. [2.0.79 release](https://github.com/gt1/biobambam2/releases/tag/2.0.79-release-20171006114010) · [2.0.76 release](https://github.com/gt1/biobambam2/releases/tag/2.0.76-release-20170808165339) · [Exact references](ORIGINAL-REFERENCES.json) · [Installer verification](ORIGINAL-INSTALLER.json)

```bash
python3 tools/literature/biobambam2/install_original.py \
  --version 2.0.79 --prefix ./biobambam2-2.0.79 --allow-download
python3 tools/literature/biobambam2/install_original.py \
  --version 2.0.79 --check --bin-dir ./biobambam2-2.0.79/bin
export BIOBAMBAM2_BIN_DIR="$PWD/biobambam2-2.0.79/bin"
```

For an offline installation replace `--allow-download` with `--archive FILE`. For 2.0.76 select that version at installation and analysis time. The supported 2.0.76 operation is `mark-original --engine bammarkduplicates`.

## Original commands

| Command | Inputs and original operation | Products |
| --- | --- | --- |
| `find-original` | A BAM in physical read order; place read 1 immediately before read 2 for the overlap search. `bamadapterfind` uses its original adapter-list and mate-overlap rules. Use `--adapters-bam FILE` for an explicit adapter library. `--clip` additionally clips in the same pass. | `reads.bam` with original adapter fields |
| `clip-original` | A tagged BAM. `bamadapterclip` acts on the original `as` and `a3` lengths. It stores clipped sequence and qualities in `qs` and `qq`. | `reads.bam` |
| `reset-original` | `bamreset resetaux=0` clears mapping fields, keeps auxiliary tags and discards secondary and supplementary alignments according to the original default exclusion. | `reads.bam` |
| `auxmerge-original` | `--bam` supplies the target-aligned BAM with single zero-based `rank_name` prefixes in ascending order. `--source-bam` supplies the corresponding prealignment records in their original order. `bam12auxmerge` uses `rankstrip=1 ranksplit=0 zztoname=0 clipreinsert=1`, the settings in the target-alignment header. The wrapper enables the original extra `sanity=1` check for names and paired-end flags. | `reads.bam` with restored tags and clipped sequence/qualities |
| `mark-original --engine bammarkduplicates` | `bammarkduplicates` marks duplicates in an aligned BAM and preserves input order. Works with 2.0.79 or 2.0.76. A released C11 human Strand-seq alignment records `markthreads=2 index=1 rmdup=0`; use `--threads 2 --index` with a coordinate-sorted input to request those settings. | `reads.bam`, `metrics.txt`, optional `reads.bam.bai` |
| `mark-original --engine bamsormadup` | `bamsormadup` sorts by coordinate, fixes mates and marks duplicates in the same original operation. | `reads.bam`, `metrics.txt` |
| `mark-original --engine study-stream` | The P056 target branch runs coordinate-sorting `bamsormadup` followed by `bamstreamingmarkduplicates`. The submitted command specifies `fixmate=1 adddupmarksupport=1`; the release's coordinate branch already enables both internally. | `sorted.bam` and `sort-metrics.txt` from stage one, `reads.bam` and `metrics.txt` from stage two |

```bash
java -jar omicsmatic.jar biobambam2 find-original --bam paired.bam --level 0 --out tagged
java -jar omicsmatic.jar biobambam2 reset-original --bam tagged/reads.bam --level 0 --out reset
java -jar omicsmatic.jar biobambam2 clip-original --bam reset/reads.bam --level 0 --out clipped
java -jar omicsmatic.jar biobambam2 auxmerge-original --bam target-ranked.bam \
  --source-bam clipped/reads.bam --level 0 --out restored
java -jar omicsmatic.jar biobambam2 mark-original --engine study-stream --bam restored/reads.bam \
  --threads 24 --level 0 --out marked
```

The P056 sequence archive contains the source CRAM program headers. The separate C11 human Strand-seq cell-line benchmark supplies a release-matched example of the 2.0.76 marking command. [P056 archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB26559) · [Independent C11 benchmark](https://www.ebi.ac.uk/ena/browser/view/ERR9995653)

The example uses a previously generated target-aligned BAM. The original P056 workflow supplied an external BWA-MEM stage and the recorded rank-splitting step before auxiliary-field restoration. Each operation accepts a new output directory. `records.tsv` gives per-stage record, alignment, duplicate flag, tag and pairing counts. The manifest records the actual original command lines and input hashes. Per-program logs retain the original output diagnostics. Indexing or remapping after clipping a mapped BAM needs the matching alignment workflow.

## Scientific controls and recovery

The original release found and clipped adapter remnants on 8,092 of 100,000 measured Altai library records. Inline clipping and explicit detection followed by clipping produced identical alignment bytes. Injecting only original row-rank prefixes and removing auxiliary fields gave a check on reinsertion: 160 of the first 2,048 records had been clipped, and the merge restored the measured sequence and quality for all 2,048. A separate test used 2,324 genuine 1000 Genomes HG00096 chromosome 20 alignments. Auxiliary restoration preserved all 11 core SAM fields for each record. The reference already carried 34 duplicate flags. After clearing every 0x400 bit, each generic marker independently recovered exactly the same 34 records, with matching read names, mate flags and coordinates. The original 2.0.79 chained sorter and streaming marker also produced 34 duplicate flags at each stage. These controls have distinct data and provenance from P056 and P082. [First package comparison](ORIGINAL-QUALIFICATION.json) · [Final package and BAI comparisons](ORIGINAL-FINAL.json) · [Replay script](../../../tools/literature/biobambam2/original_qualify.py)

To replay the release comparisons, restore `Altai.bam` and `HG00096.bam` using the generation-specific commands in the reference manifest. Install both versions, make `samtools` available, and use the exact project JAR to run the comparator. The flags accept separate installations for direct and packaged runs.

```bash
python3 tools/literature/biobambam2/original_qualify.py --jar omicsmatic.jar \
  --altai Altai.bam --hg HG00096.bam \
  --direct-v79 ./direct-2.0.79/bin --direct-v76 ./direct-2.0.76/bin \
  --package-v79 ./biobambam2-2.0.79/bin --package-v76 ./biobambam2-2.0.76/bin \
  --out original-comparison
```

**SKIP3** identifies an unavailable BAM, executable or matching release. Supply a complete BAM or restore the required version, then rerun using a new output directory. **FAIL2** covers malformed BAM, unsupported version/operation combinations, incompatible rank input or errors in the original program. Inspect `WARNINGS.md` for the action. For auxmerge, use the target-aligned BAM in original rank order together with the exact prealignment source. A clipping run with no adapter length tags can legitimately complete without changing the reads and emits a warning.

The 24-thread P056 sorter reached the Linux soft open-file limit of 1,024 on a 103,488-pair validation panel. If the original log reports “Too many open files”, inspect `ulimit -Sn` and `ulimit -Hn`. Where the hard limit permits, run `ulimit -Sn 16384` in the launch shell before retrying, or select fewer sorting threads.
