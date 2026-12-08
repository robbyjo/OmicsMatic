# Original VEST4 annotation with OpenCRAVAT

`vest4 original` runs Karchin Lab's VEST module 4.5.2 with its 4.0.0 score database, OpenCRAVAT 3.2.4, the GENCODE 47 hg38 mapper 1.47.1 and its GRCh38 reference. It looks up existing human variant scores for mapped missense, stop-gain and stop-loss consequences. The exact installations used in P103 and P174 were unavailable. [OpenCRAVAT module distribution](https://registry.opendata.aws/open-cravat/) · [OpenCRAVAT framework](https://pypi.org/project/open-cravat/3.2.4/)

## Install and run

The framework uses the MIT license. OpenCRAVAT directs commercial users of VEST to Johns Hopkins for licensing. This qualification used a private academic installation. For permitted use on Linux, run the following with Python 3.12, venv, pip and curl. The installer records archive and installed member checksums. The VEST score database occupies 9,748,271,104 bytes after extraction. [Licensing FAQ](https://www.opencravat.org/faq/) · [Runtime inventory](ORIGINAL-RUNTIME.json)

```sh
runtime="$HOME/.local/opt/omicsmatic/vest4/4.5.2"
python3 tools/literature/vest4/original_install.py /path/to/new-install-work "$runtime"
java -jar omicsmatic-0.4.1.jar vest4 original \
  --input variants.tsv --build GRCh37 --runtime-dir "$runtime" --out new-vest-results
```

Supply VCF or tab-separated `chrom`, one-based `pos`, `ref`, `alt` and optional `id`. The command accepts gzip, repeated rows and multiple ALTs. GRCh37/hg19 runs use OpenCRAVAT's bundled hg19-to-hg38 chain. Both builds then use the same hg38 mapper and score database. Only distinct single-base A/C/G/T substitutions enter the original framework. The staged VCF contains genomic alleles and synthetic identifiers. The source job reads local modules and has disabled network endpoints for usage reporting and the module store.

- `annotations.tsv` gives one row per input ALT, including mapped GRCh38 allele, mapper transcript, selected VEST transcript, maximum score, p-value, BP4/PP3 labels and status.
- `transcripts.tsv` preserves each matched transcript with its source version, scores and labels. The module joins transcript IDs after removing version suffixes and selects the first maximum in its database ordering.
- `original/result.sqlite` retains the unchanged upstream output when a substitution enters the framework. `source-summary.json` records versions, result counts, code hashes and verified data sizes. The installation inventory records full data hashes.
- **Warnings and recovery.** Check the build and reference allele for `ref_mismatch` or `outside_reference`. These rows have empty exported scores. `no_score` means a mapped allele lacked a VEST score. `unmapped_or_rejected` means the original job supplied no joined record for that input. Unsupported alleles remain visible with a reason. Missing runtime components produce **SKIP3** with restoration instructions. An unsuccessful analysis produces **FAIL2**. Retry with a new result directory.

VEST's SQL looks up chromosome, position and ALT. Before exporting a result the adapter independently checks the mapped REF in the installed GRCh38 two-bit reference. The original SQLite always retains source output.

## Source and paper comparisons

| Comparison | Result |
| --- | --- |
| Complete bundled 2018 test | The released example had 20 tagged inputs and 19 distinct variants. It yielded 13 scored variants. All 13 scored substitutions matched the historical maximum, p-value and exact selected transcript/version. One further substitution and five indels lacked a historical score. |
| P174 KDM2A | All 11 published scores matched their specified Ensembl transcript. None matched the original per-allele maximum. VEST supplied 37 transcript scores across these alleles. |
| Independent dbNSFP 4.7a chr11 panel | All 581 comparable transcript scores matched exactly. Another 192 dbNSFP transcript scores had no corresponding transcript in the original results. Per-allele maxima matched for 252 of 363 alleles. |
| P103 GRCh37 | Of 25,472 distinct alleles, 25,010 had a score, 458 mapped without one and four lacked a joined output. The original SQLite contains four repeated internal IDs with identical coordinates and transcript results. All 25,468 mapped reference alleles agreed with GRCh38. |
| P103 deposited scores | Of 24,683 distinct published allele–score pairs on 24,554 alleles, 22,794 matched at least one original transcript and 22,637 matched its maximum. The deposit assigns multiple scores to 127 alleles. Of 918 alleles with missing deposited scores, 870 received an original score. |

The P103 benchmark joins the genomic allele and published numeric value. A numerical match alone cannot identify the transcript that produced a particular paper value. [Direct comparison](ORIGINAL-SOURCE-COMPARISON.json) · [Historical key and original module](https://opencravat-store-aws.s3.amazonaws.com/modules/vest/4.5.2/vest.code.zip)

## Reproduction and custody

The [installer](../../../tools/literature/vest4/original_install.py) records original versions, archive hashes and installed members. The [source runner](../../../tools/literature/vest4/original_direct.py) executes the released CLI. The [source checks](../../../tools/literature/vest4/original_reference_check.py) compare the historical key, independent panel and both paper tables. The [packaged replay](../../../tools/literature/vest4/original_compare.py) checks mapped alleles, transcript IDs, scores, p-values, confidence labels and recovery behavior. The [public reference receipt](ORIGINAL-REFERENCES.json) gives the exact framework restore command. The VEST database and study-level measurements stay on the authorized host.
