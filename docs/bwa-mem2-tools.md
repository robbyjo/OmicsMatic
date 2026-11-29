# BWA-MEM2 index and alignment

`bwa-mem2-tools` runs the complete original BWA-MEM2 2.2.1 or 2.3 Linux x86_64 distribution. Native Java audits check the entire original reference, both indexed nucleotide strands, every original FASTQ mate and every reported SAM CIGAR/NM/MD base. The original aligner supplies alignment selection and confidence scores. Read the [qualification](literature/bwa-mem2-workflow-validation/QUALIFICATION.json) for the exact tested configurations and producing JAR identities.

## Warnings, errors and required actions

- **SKIP3 / exit 3:** the exact runtime or a permitted OS/CPU/dependency is missing or forbidden. The dependent analysis is skipped. Prepare the complete exact original distribution separately where installation and execution are permitted, then use a new output directory. Keep all diagnostic files.
- **FAIL2 / exit 2:** input, source, integrity or capacity failure. No complete result is admitted. Read `FAILURE.json`, `WARNINGS.md` and the complete original process stderr. Keep every original input, output, failed attempt and producing JAR. Correct the named cause before using a new output directory. Do not reduce inputs/indexes, repair identifiers, replace unknown bases or change expected results to pass.
- The official **2.3 distribution reports `2.2.1`**, including SAM `@PG VN`. Its original source still defines that version constant. This adapter selects the release from the identities and modes of all ten original files. It preserves the original banner and output. A banner alone cannot identify this release.
- Original BWA-MEM2 strips **any terminal `/digit`** from a sufficiently long read name. Original headers remain captured; projected source names, original file/mate order and duplicate multiplicity are checked without renaming or deduplication.
- The original index replaces unknown reference symbols with **seed-11 filler**. The native audit verifies the literal source mapping and every generated filler base. Filler is not a biological sequence. Original unknown symbols and runs remain in the reference report.
- Unmapped reads, unreported secondary SEQ/QUAL, zero MAPQ and source AS/XS/SA/MAPQ remain explicit. The audit does not recompute alignment confidence or prove optimal/unique biological mapping. Missing results provide no negative biological evidence.

## Runtime setup

Use Java 17 or later. Source execution requires Linux x86_64, a supported CPU, `/proc`, `/usr/bin/setsid`, `/usr/bin/prlimit` and the original distribution's required shared libraries. A permitted WSL environment can supply Linux. Portable native `--verify` works with Windows or Linux Java and does not execute the Linux program.

Download an original archive from the official [2.2.1 release](https://github.com/bwa-mem2/bwa-mem2/releases/tag/v2.2.1) or [2.3 release](https://github.com/bwa-mem2/bwa-mem2/releases/tag/v2.3). The exact archive, source commit, all file hashes and original Unix modes are in [the packaged profiles](../src/main/resources/org/jlinalg/omics/bwa-mem2/PROFILES.json). Use a **new native Linux prefix**, retaining all ten files directly inside it: dispatcher, all five SIMD executables, LICENSE, NEWS, README and README-ori. Preserve original modes. Some WSL mounts of Windows files do not expose those modes; use the native Linux filesystem when this occurs. Do not change a binary or remove unselected SIMD variants to accommodate the host.

Archive hashes establish integrity against the retained distribution, not authentication. Release 2.3's publisher SHA256 was checked; the 2.2.1 release supplied no publisher SHA256 in the audited assets. Original runtime payloads are not bundled into OmicsMatic. Analysis commands never install or repair software.

## Commands

```text
java -Xmx3g -jar omicsmatic-0.4.1.jar bwa-mem2-tools --help
java -Xmx3g -jar omicsmatic-0.4.1.jar bwa-mem2-tools --request index.json --out /new/index-bundle
java -Xmx3g -jar omicsmatic-0.4.1.jar bwa-mem2-tools --request align.json --out /new/alignment-bundle
java -Xmx3g -jar omicsmatic-0.4.1.jar bwa-mem2-tools --verify /saved/bundle --scratch /new/native-check
java -Xmx3g -jar omicsmatic-0.4.1.jar bwa-mem2-tools --replay /saved/bundle --request replay.json --out /new/replay --scratch /new/baseline-check
```

The standalone packaged entrypoint is also available: `java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.BwaMem2ToolsCli ...` with the same options. Every output/scratch directory must be new and disjoint from inputs, runtimes, saved bundles and the original complete index. Keep the exact original producing JAR with each saved bundle. A newer JAR cannot verify or refresh that older bundle's producer identity.

## Closed request schema

Every listed key is required. Unknown keys fail. Paths inside a source request are canonical absolute Linux paths; there is no assembly, path, paired-read, trimming or filename inference. An artifact is `{"file":"/actual/file","bytes":123,"sha256":"64 lowercase hex characters"}`. Calculate the identity over the entire original file, including gzip bytes. FASTA and FASTQ can be plain text or gzip detected by content. The parser retains literal input bytes, comments, case, record order, qualities and duplicate names; it checks the original source's read-name/nucleotide projection separately.

An INDEX request has these fields:

```json
{
  "schema_version": 1,
  "mode": "INDEX",
  "release": "2.3",
  "runtime_root": "/actual/complete-original-runtime",
  "reference": {"file": "/actual/entire-reference.fa.gz", "bytes": 123, "sha256": "REPLACE_WITH_FULL_ORIGINAL_FILE_SHA256"},
  "index": null,
  "read1": null,
  "read2": null,
  "threads": 1,
  "alignment": null,
  "capacities": {
    "file_bytes": 67108864,
    "decoded_bytes": 67108864,
    "line_bytes": 1048576,
    "reference_bases": 10000000,
    "reference_contigs": 10000,
    "reference_ambiguity_runs": 1000000,
    "read_bases": 1000000,
    "reads": 1000000,
    "read_total_bases": 100000000,
    "sam_records": 1000000,
    "bundle_bytes": 134217728,
    "bundle_members": 10000
  },
  "process_limits": {
    "wall_millis": 300000,
    "address_space_bytes": 34359738368,
    "cpu_seconds": 300,
    "file_bytes": 67108864,
    "open_files": 1024,
    "workspace_bytes": 134217728,
    "file_count": 10000,
    "processes": 64,
    "threads": 128,
    "sampled_rss_bytes": 17179869184,
    "monitor_millis": 100
  }
}
```

The path/identity are placeholders; replace both byte count and SHA256. These capacities describe the small complete generated validation fixture. Set explicit capacities sufficient for **your entire input and all outputs**. Human and wheat reference indexes need substantially larger byte, base, memory and time capacities. A capacity failure does not authorize dropping contigs, reads, index files or ambiguity runs. `file_bytes` is a per-file cap; decoded/reference/read caps cover their named full populations. `reads` and `read_total_bases` include both mates. Bundle budgets count all logical members/bytes, including two names for the complete SAM even when an owned hard link saves physical space. Process limits apply to each bounded health/source session; the Java process also needs an appropriate heap.

INDEX calls original `index -p ...` on the entire captured reference and retains all five original `.ann`, `.amb`, `.pac`, `.0123` and `.bwt.2bit.64` files. The result is `OUT/index-manifest.json`, with complete sibling `captures/`, `index/` and native report bindings. Retain the entire bundle. The native audit checks every `.ann`/`.amb` field, packed reference byte including padding/footer and both complete `.0123` strands, with an independent seeded ambiguity implementation. BWT bytes are captured and pinned; the Java component does not reconstruct the FM-index algorithm.

For ALIGN retain the same top-level keys and capacities, set `mode` to `ALIGN`, set `reference` to null, bind `index` to the entire INDEX result manifest and `read1` to the complete original FASTQ. Set `read2` to the complete second mate file or null for single-end input. Set `alignment` to:

```json
{
  "read_group": "original.RG",
  "sample": "original.sample",
  "library": null,
  "soft_clip_supplementary": false,
  "mark_shorter_split_secondary": false,
  "seed_length": null,
  "minimum_score": null,
  "insert_size": null
}
```

These explicit metadata fields become original `-R` with `PL:ILLUMINA`; they must be representable without changing literal field values. `threads` becomes source `-t`. Boolean fields select `-Y` and `-M`. Optional integers select `-k` and `-T`; null omits the option and retains the selected source's default. `insert_size` is either null or four **literal decimal strings** in original source order: `["400","20","500","300"]` means `-I 400,20,500,300` (mean, standard deviation, maximum, minimum) and requires both whole mate files. Other parameter combinations need configuration-specific validation; the qualified baseline profiles are enumerated in the qualification record.

The selected release must match the index manifest's original release. All five index files, the whole reference and original native report are captured and verified. An unexpected `.alt` or other index-directory member fails explicitly; it is never ignored or deleted. ALT-aware inputs require their own qualified workflow. No incomplete or foreign index is silently repaired or rebuilt.

## Results and verification

`alignment.sam` and `source-process/process.stdout` retain the entire original SAM, including original header paths and program metadata. Native checks validate the whole dictionary, declared read group, every original primary mate in input order, duplicate multiplicity, strand/quality/clipping, and every CIGAR, NM and MD base against the complete verified original index. Secondary SEQ/QUAL omissions remain counted. No trimming, duplicate marking, BAM conversion, peak calling, variant calling, author reference construction or downstream filtering is performed.

`native-reference.json`, `input-inspection.json` and `native-alignment.json` expose the assessed scope and unassessable source fields. `WARNINGS.md` links interpretation to required action. Only a sealed successful `COMPLETED.json` with `analysis-status.json` admitting results is a completed scoped analysis. `WORKFLOW-COMPLETED.json` alone is an intermediate state and never admits a result.

Portable verification checks every saved file and directory, the original JAR, request, complete captured data, process limits/cleanup, selected runtime metadata, source command and recomputed native reports. It preserves the saved bundle. It checks saved source evidence; it does not rerun the Linux program or authenticate a maliciously fabricated evidence bundle. Fresh replay additionally verifies the baseline and runs the original executable on unchanged complete input bytes and scientific/capacity settings. Only external artifact locations and runtime location can change. Every original index component, or every SAM body byte, must match. Path-dependent original headers stay retained and are validated separately.

## Paper scope

The three reviewed uses are P033 (2.2.1 with `-Y`, sex-specific hg38/T2T references), P065 (2.2.1 mapping trimmed ATAC/ChIP reads to an augmented hg38 reference) and P171 (2.3 defaults in the Kronos whole-genome workflow). The adapter supplies bounded original index/alignment capabilities. Author-specific reference construction, trimming, downstream SAMtools/deepTools/LUSH steps, unreported settings, full biological data and complete paper reproduction remain separate. The native components add no second tool-family credit.
