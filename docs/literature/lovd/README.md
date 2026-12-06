# LOVD variant exports and published study comparisons

OmicsMatic reads local Leiden Open Variation Database (LOVD) 3 export files and reconciles the published APC and JAG1 study tables. Each command writes its results, input checksums and warnings to a new output directory. [Paper comparisons](PAPERS.md) · [File and query formats](NATIVE.md) · [Original LOVD comparison](ORIGINAL.md) · [LOVD3 manual](https://www.lovd.nl/3.0/docs/manual.html)

| Command | Inputs | Outputs |
| --- | --- | --- |
| `lovd variants` | A LOVD3 text or gzip export, optional gene, transcript, exact query keys and classification column names | One row per genomic record and associated transcript observation in `variants.tsv`. A supplied query file adds `matches.tsv` with every match and every missing query. |
| `lovd study-apc` | Yin et al., supplemental Table S2 workbook | All published `apc-variants.tsv` records, source memberships and transitions between initial, algorithm-assisted and follow-up classifications. |
| `lovd study-jag1` | JAG1 control workbook (Table S3) and assay workbook (Table S2) | Every published control, its reported source, genomic allele match and, where available, its measured assay class. Unmatched controls remain visible. |

### Query a dated gene export

```sh
java -jar omicsmatic.jar lovd variants --export APC.txt.gz --gene APC --queries keys.tsv --out apc-lookup
```

A query file is tab-delimited. For example, this query looks up the transcript spelling used by the APC authors. Use the transcript accession **with its version** for coding changes, and the chromosome with a genomic query. Select `record_id` for an installation's own record or `dbid` for the reported LOVD database identifier. Different installations can reuse local IDs. Retain the installation, download date and assembly alongside the export. [APC study](https://doi.org/10.1016/j.ajhg.2024.09.002)

```tsv
query_id	namespace	value	gene	transcript
apc-c1902	hgvs_c	c.1902T>G	APC	NM_000038.6
```

### Reproduce the published study comparisons

```sh
java -jar omicsmatic.jar lovd study-apc --workbook APC-mmc2.xlsx --out apc-study
java -jar omicsmatic.jar lovd study-jag1 --truth JAG1-mmc3.xlsx --assay JAG1-mmc2.xlsx --out jag1-study
```

Use the original, unedited workbook from each paper. Both publishers called a file `mmc2.xlsx`; the two files contain different studies. Gene, transcript and source identifiers remain associated with the original observation. A functional assay result and a reported clinical classification occupy separate fields. [APC supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568752/#supplementary-materials) · [JAG1 supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339624/#supplementary-materials)

### Warnings and required actions

- **SKIP3** means an input could not be found. Restore the named export or workbook and retry in a new output directory.
- **FAIL2** means the export, query or workbook could not be interpreted. Inspect the reported line, worksheet or column and use the original file and supported schema. The failure directory contains the diagnostics.
- **For historical database replay**, use the dated snapshot from the relevant installation. The APC supplement preserves both source memberships but gives a single reported identifier for each of the 780 shared rows. For JAG1 the original control table supplies eight LOVD-attributed alleles without database record accessions. Both published comparisons can be reproduced directly from the supplements. To obtain additional database fields, use an authorized export provided by that installation. [LOVD download rules](https://www.lovd.nl/3.0/faq)
