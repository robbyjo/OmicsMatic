# Import paired human single-cell archives

[R046, data curation and mapping](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/#Par46) used two routes when assembling a human intestinal cell atlas. Inspect the submission record first. This importer works with local files. It cannot identify a barcode from length alone.

| Available original files | Command | Required upstream program |
| --- | --- | --- |
| Submitted 10x gene-expression BAM when the SRA lacks its barcode read | `atlas-fastq bam` | [10x bamtofastq 1.3.2](https://github.com/10XGenomics/bamtofastq/releases/tag/v1.3.2) |
| Paired SRA retaining the barcode read | `atlas-fastq sra` | [NCBI SRA Toolkit 2.11.0](https://ftp.ncbi.nlm.nih.gov/sra/sdk/2.11.0/) |
| Paired FASTQ files already supplied | No conversion required | None |

Use the [public file lookup](srapath.md) on archived metadata to locate an original submission. Confirm the correct run, rights of access and read layout. The paper gives software versions but does not specify flags or assign a route to each run. The settings below are implementation choices. The validation uses synthetic archives. It does not reproduce individual atlas libraries.

## Check prerequisites first

Use Java 17 or newer and an executable from a trusted installation. Tests used Linux x86-64. Check available space for the complete compressed output and its temporary staging area. Keep sensitive inputs, converted files, logs and manifests in an appropriate private directory. Use a new destination each time.

**SKIP3** means the program or file is missing, inaccessible or unconfigured. If installation is permitted, obtain the named version from its publisher and supply its executable path. Otherwise skip this import. For NCBI configure the standard launcher with `vdb-config --interactive` in your installation or give the path to the bundled `fastq-dump-orig.2.11.0` local extractor. This command never installs a program or takes a remote run ID.

**FAIL2** indicates a wrong release, unsupported input, timeout, converter error, mismatched output or invalid destination. Read stderr, `WARNINGS.md`, `analysis-status.json` and any `version.log` or `conversion.log`. Correct the indicated problem before retrying. Existing destinations remain unchanged. Skips and failures publish no converted files. **NO_RESULT** returns exit 0 with no pairs. Confirm that the source contained primary records.

## Convert one local file

```sh
java -jar omicsmatic.jar atlas-fastq bam --input original.bam --executable /path/to/bamtofastq --out from-bam
java -jar omicsmatic.jar atlas-fastq sra --input paired.sra --executable /path/to/fastq-dump --out from-sra
```

Set `--r1-bases N` to the documented **total** first-read length including the barcode and UMI. A mismatch rejects the conversion. If the value is unknown, omit it and inspect the warning and observed lengths. Conversion has a default time limit of 86,400 seconds. Set `--timeout SECONDS` for a different positive limit.

- **BAM.** The supported 10x layout has one unpaired primary record per pair. The importer checks the BGZF terminator and CRC, declared read groups with safe names and lane numbers 1 through 999, and the original header directives `R1(CR:CY,UR:UY)`, `R2(SEQ:QUAL)` and optional `I1(BC:QT)`. Supply the complete original tags. Legacy inferred groups, custom directives and ambiguous output paths are rejected. Secondary and supplementary records do not contribute to the primary count. The [original converter](https://github.com/10XGenomics/bamtofastq/blob/6ecf67d596c27fb04ce1348aa78396caafab393f/src/main.rs) runs with one thread and its default file splitting. Order can differ from the original submission.
- **SRA.** Supply an unencrypted local archive with exactly two complete mates per spot. The [2.11.0 converter](https://github.com/ncbi/sra-tools/blob/e2117adf073f748cc48412c55acdc9bfe679a2d1/tools/sra-dump/fastq.c) runs with `--split-files --gzip` to retain technical reads. The related `--split-3` setting skips them in this release. Singletons, extra read files and unequal counts fail the paired import. A paired result still requires independent confirmation of barcode identity. If the archive omitted that read, investigate the original BAM.

## Inspect the output

`fastq/` preserves the upstream layout, including per-group folders for BAM. `files.tsv` records relative paths, read labels, counts, length ranges and compressed SHA-256 hashes. `summary.tsv` gives the program and number of pairs. `manifest.yaml` records options and hashes. The adapter streams all outputs in lockstep, checks names, sequence and quality lengths, uppercase ACGTN, gzip integrity and converter totals. Check warnings even after exit 0. Neither import performs mapping or cell calling.

## Reproduce the checks

The standalone [comparison](atlas-fastq/verify.py) checks the original Linux release hashes, creates four synthetic pairs using SAMtools, NCBI latf-load and kar, and compares every decompressed byte with a direct upstream invocation. It independently checks the expected sequences, qualities, record counts, file sets and lengths, rejects wrong runtimes and width mismatches, and tests missing programs, header-only BAM and collision handling.

```sh
python3 docs/literature/atlas-fastq/verify.py --java /path/to/java --jar omicsmatic.jar \
  --samtools /path/to/samtools --toolkit /path/to/sratoolkit.2.11.0-ubuntu64/bin \
  --bamtofastq /path/to/bamtofastq --out comparison.json
```

Add `--launcher` to test a configured NCBI launcher as well as its bundled extractor. The verifier uses a temporary directory below the working directory. If the listed dependencies are unavailable, skip the comparison.
