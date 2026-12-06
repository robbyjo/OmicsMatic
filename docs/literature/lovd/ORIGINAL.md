# Original LOVD export qualification

OmicsMatic reads variant records from an existing LOVD export. We checked that reader against the unchanged PHP exporter in Leiden University Medical Center’s **LOVD 3.0 Build 30**, tag `3.0-30`, commit `759f5cdcd962325149f2ce7274f4a59897693e2a`. The exporter writes `3000-300` in its first line. The official Selenium reference file intentionally replaces the installed version with `????-???` and timestamps with placeholders before comparing its expected output. An export header identifies the producing instance independently of the release used for this qualification. [Official release](https://github.com/LOVDnl/LOVD3/tree/759f5cdcd962325149f2ce7274f4a59897693e2a) · [Upstream reference test](https://github.com/LOVDnl/LOVD3/blob/759f5cdcd962325149f2ce7274f4a59897693e2a/tests/selenium_tests/admin_tests/verify_full_download.php)

## Human variant observations

Emilie Pasche’s CC BY 4.0 research deposit contains 803 reviewed gene and protein-change observations drawn from a 2017 LOVD dataset. BRCA1 contributes 403 observations and 402 distinct protein tokens. BRCA2 contributes 400 distinct observations. We preserved all 803 rows, including the repeated BRCA1 entry. The deposit supplies gene symbols and literal protein changes. It supplies no transcript accession, genomic allele, genome coordinate, clinical significance or patient data. [Research dataset and license](https://doi.org/10.5281/zenodo.7661195) · [Publication](https://doi.org/10.1093/database/baad017)

The qualification installed the original 32-table database using its PHP installer. It loaded the published gene/protein pairs into a dedicated local instance using MariaDB 10.11.14 and PHP 8.3.6. Each source observation received a local database ID. Each gene’s required transcript foreign key used an explicitly labeled `UNSPECIFIED-` container. The initialized genome build belongs to the test instance. Variant coordinates and classifications stayed empty. The database listened only on a private Unix socket.

For each gene, unmodified `download.php` returned a complete gene export. Each exported genomic variant ID joined to one transcript variant, and each transcript ID joined to its gene in the separate transcript table. OmicsMatic reproduced **all 803** literal protein-change fields, padded database IDs and physical source line pairs. The comparison also verified empty missing-value fields and the absence of case records. These are tests of information preservation across the original export. [All-row comparison](ORIGINAL-COMPARISON.json)

## Access and format

The original public-gene route requires the instance to allow downloading that gene. It includes marked or public variants and hides restricted columns. Our local instance refused a download after the gene’s download setting was disabled, excluded a non-public fixture row and required manager clearance for a complete database download. The software license and the terms of a separately operated clinical database apply to different material. The Global Variome shared instance prohibits web scraping. This study used the licensed research deposit and local GPL software. [Versioned exporter](https://github.com/LOVDnl/LOVD3/blob/759f5cdcd962325149f2ce7274f4a59897693e2a/src/download.php) · [LOVD documentation](https://www.lovd.nl/3.0/docs/) · [Global Variome shared instance terms](https://databases.lovd.nl/shared/docs/)

Each LOVD3 section has its own columns, declared count and zero or more records. Empty sections can contain only the section heading and count. Column names appear as `"{{id}}"`; the exporter escapes quotes, backslashes, line breaks and tabs in data. The LOVD3 format permits one genomic variant to appear on multiple transcripts. Numeric IDs are internal to an instance. Separately deposited or regenerated exports can use different IDs and timestamps. [Original import specification](https://www.lovd.nl/3.0/docs/manual.html)

## Reproduce

Restore both original objects with the generation-specific commands in the reference receipt. The source archive includes the GPL license, original exporter, installer and synthetic software fixtures. The second object is Pasche’s original two-column file. Only these upstream originals were placed in the reference bucket. [Objects, generations, hashes and archive members](ORIGINAL-REFERENCES.json)

On Linux x86-64, the following commands require Python 3.12 or later, Java, and `dpkg-deb`. The helper restores the ten SHA-256-pinned Ubuntu packages inside a new working directory. An existing extracted matching toolchain can be supplied with `--ubuntu-root`. Use a short workspace path for the MariaDB Unix socket. The helper stops its own fixture server on completion. [Source harness](../../../tools/literature/lovd/original_export.py) · [Ubuntu package locks](../../../tools/literature/lovd/original_packages.json)

```sh
python3 tools/literature/lovd/original_export.py \
  --refs /private/restored-lovd --work /tmp/lovd-replay --out /private/lovd-exports

python3 tools/literature/lovd/original_compare.py \
  --observations /private/restored-lovd/benchmark_lovd_zenodo.txt \
  --exports /private/lovd-exports --jar /tools/omicsmatic.jar \
  --work /private/lovd-java-check --out /private/lovd-comparison.json
```
