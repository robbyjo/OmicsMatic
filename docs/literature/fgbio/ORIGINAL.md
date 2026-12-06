# Original fgbio workflow controls

Two studies reported different fgbio releases. The P036 workflow uses paired molecular tags, duplex consensus and hard clipping. P137 reports adjacency grouping and molecular consensus for targeted FFPE sequencing. The controlled EGA cohorts were unavailable for either historical replay. P137 describes its deposited FFPE BAMs as already UMI-resolved. A raw or pre-group tagged input would be needed to check historical family membership. [P036](https://doi.org/10.1038/s41586-025-09792-4) · [P137](https://doi.org/10.1038/s41588-025-02349-1) · [Study source audit](STUDY-SOURCES.json)

| Control | Raw alignments | Grouped alignments | Called consensus | Passed filter | Hard clipped |
|---|---:|---:|---:|---:|---:|
| P036, known human-reference duplex templates | 84 | 84 | 6 | 6 | 6 |
| P036, external observed human reads | 19,802 | 16,184 | 24 | 24 | 24 |
| P137, known three-FASTQ simplex index | 84 | 84 | 16 | 12 | — |
| P137, external observed human reads | 19,802 | 15,780 | 13,638 | 1,758 | — |

The observed reads are the complete public 1% fastquorum fixture from human peritoneal fluid sample SRR6109255, comprising 9,901 input pairs. Its provider declares `10M1S+T` on both reads. The P036 designed fixture exercises `8M1S142T` on both reads, as set in the study's workflow. The P137 designed fixture takes an 8-base tag from a third read. The P137 historical index layout and calling minimum were unreported. The control calls with a minimum of one read and then uses the reported filtering minimum of two. Both profiles map to the provider's GRCh38 chromosome 17. P137 uses ZipperBams 2.2.1 as a separately identified tag-preserving alignment step. [Public sequencing fixture](https://github.com/nf-core/test-datasets/tree/2ca9f8176f1f40ec1124c5182c58524766c95411) · [P036 pipeline](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/modules/preprocessing.nf)

All four original and packaged chains matched every alignment field, typed auxiliary tag, record order and header field apart from recorded program command lines with different staging paths. Each retained index reproduced all query records in every occupied 16-kb window and the leading window. All ten metrics tables were byte-identical and all 16 PDF pages matched pixel for pixel at scale 1. Native P137 grouping matched the original 1.3.0 software on 537 tagged-release fixture alignments, 84 designed simplex alignments and 15,780 alignments from the external human data. Comparisons include the molecular-family histogram and integer MI identifiers. [Scientific comparisons](ORIGINAL-COMPARISON.json) · [Original upstream grouping test](https://github.com/fulcrumgenomics/fgbio/blob/e172300a9423b3afccb4ef4f69a58e55ba10b4d4/src/test/scala/com/fulcrumgenomics/umi/GroupReadsByUmiTest.scala)

**Empty results and missing UMIs.** The original returns a valid empty BAM and a header-only histogram when no alignment qualifies. The packaged commands warn when this occurs. Check the input count and mapping-quality threshold before interpreting an empty result. A retained primary alignment missing RX causes the original to exit 1 and the project to return FAIL2. Restore the correct tagged input and rerun in a new directory. [Measured edge cases](EDGE-CASES.json)

## Reproduce the observed control

Run from the repository root with Java 21, BWA 0.7.17-r1188, SAMtools 1.19.2, Python 3, and Rscript with ggplot2 and scales. Set `RUN` to a new working directory and `JAR` to the current project package. The original JARs require no cluster scheduler or hosted CI. The original release binaries and acquired inputs are verified before use. [Runtime identities](RUNTIME.json) · [Reference restore commands](REFERENCES.json)

```bash
mkdir -p "$RUN"
python3 tools/literature/fgbio/runtime.py --root "$RUN/fgbio" --install --out "$RUN/runtime.json"
python3 tools/literature/fgbio/references.py --dir "$RUN/references" --out "$RUN/sources.json"
bwa index "$RUN/references/chr17.fa"
for profile in P036 P137; do
  args=(--profile "$profile" --reference "$RUN/references/chr17.fa" --bwa "$(command -v bwa)" --jar-dir "$RUN/fgbio" --read1 "$RUN/references/SRR6109255_1.fastq.gz" --read2 "$RUN/references/SRR6109255_2.fastq.gz" --rs1 10M1S+T --rs2 10M1S+T)
  python3 tools/literature/fgbio/workflow_control.py "${args[@]}" --out "$RUN/direct-$profile-observed"
  python3 tools/literature/fgbio/workflow_control.py "${args[@]}" --packaged "$JAR" --out "$RUN/final-$profile-observed"
done
```

The conformance SAM can be rendered with `python3 tools/literature/fgbio/p137_fixture.py --out "$RUN/fixture-p137"`. The full comparator additionally needs the known-template controls, `pysam==0.22.1` and `pypdfium2==4.30.1`. The original R plotting output was qualified with ggplot2 4.0.3 and scales 1.4.0. [Validation sources](../../../tools/literature/fgbio/)
