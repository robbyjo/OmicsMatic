# Original BCL Convert

**Licensed conversion was skipped.** The user chose public-data analysis. The authorized Linux host had no configured `BCL_CONVERT_EXECUTABLE`, no executable on `PATH`, and no installation at the four checked standard paths. No vendor software was downloaded, installed or invoked. The standalone license covers internal noncommercial processing of data generated on an Illumina sequencer owned and operated solely by the licensee. Use a licensed installation on an eligible host with an eligible run and matching original sample sheet. [Illumina downloads](https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html) · [Illumina standalone terms, sections 1–2](https://support.illumina.com/content/dam/illumina-support/documents/downloads/software/BCLConvert/release-notes/200056934_00_BCLConvert_Standalone_EULA.pdf)

## Run an eligible conversion

```sh
java -jar omicsmatic.jar bcl-convert convert-original \
  --executable /usr/local/bin/bcl-convert --require-version 3.9.3 \
  --run-folder /sequencing/completed-run --sample-sheet /sequencing/completed-run/SampleSheet.csv \
  --out /analysis/new-output
```

P051 used 3.6.3, P158 used 3.9.3, and P029 gave no edition. Omitting `--require-version` records the installed release identified by the product banner. The command passes the run folder and sheet to the original executable, enables the vendor's strict missing-file check, and requests conventional gzipped FASTQs for the run and lanes specified by the sheet. Use the study's actual sheet to reproduce its index design, chemistry, trimming and read-cycle settings. [Illumina 3.6.3 command and file documentation](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/bcl_convert/bcl-convert-v3-6-3-software-guide-1000000163593-00.pdf) · [Published study roles](../illumina-studies/SOURCE-ROLES.json)

Successful runs retain vendor products under `fastqs/`. OmicsMatic reads the gzip streams through their end, checks four-line template records, verifies equal record counts in paired files and sums R1 across samples and undetermined reads. This sum must match the original demultiplex report's 64-bit passing-filter total. The check covers whole-run yield. The biological assignment of an individual sample requires the operator's correct sheet. The original FASTQ list is retained along with `fastqs/fastq-list-relative.csv`, whose paths resolve from `fastqs/` after publication of the output directory.

**SKIP3** identifies an unavailable runtime, version or instrument input. **FAIL2** identifies an unsuccessful conversion or a failed output check. Follow `WARNINGS.md` and the retained `version.log` or `original.log`, then retry in a new directory. A successful zero-yield run and a nonempty original warnings log each produce a warning. Partial reads from a failed run are discarded.

## Public evidence

The archived MultiQC examples include seven demultiplex reports and two FASTQ lists. Python's standard CSV reader independently summed 4,751,957,120 passing-filter templates across two lanes in the 3.6.3 single-run report, including 213,758,403 undetermined. The four lanes in the 3.9.3 report totaled 11,558,990,434, including 11,526,081,552 undetermined. These are released technical reports from other runs. The immutable GCS generation, individual source URLs, checksums, lane counts and restore commands are available in the reference manifest. [Upstream report collection](https://github.com/MultiQC/test-data/tree/4159d29d23f07e6820f2aa4ef8d295623d8a3890/data/modules/bclconvert) · [Reference manifest](ORIGINAL-REFERENCES.json)

The packaged adapter verifier uses an explicitly labeled process test double to exercise command construction, edition matching, output checks and failure handling. The missing-runtime case launches no executable. The test double emits one fixed technical FASTQ record. No case measures the vendor's demultiplexing algorithm. [Verification script](../../../tools/literature/bcl-convert/qualify_original_adapter.py) · [Packaged outcomes](ORIGINAL-ADAPTER.json)
