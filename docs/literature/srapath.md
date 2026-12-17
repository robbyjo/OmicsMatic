# Locating original public files in human SRA metadata

[R046](https://doi.org/10.1038/s41586-024-07571-1) used srapath 2.11.0 to locate original submitted 10x BAM files when the archive lacked the barcode read. OmicsMatic implements the public location lookup in Java using a saved [NCBI SRA EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/#chapter4.EFetch) metadata response. See [NCBI format descriptions](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/) for the distinction between submitted and normalized files.

**Check status and warnings before using a result.** SKIP3 means the XML is missing or no public 10x location qualifies. Check that you have a full experiment package for the correct runs and that the original file has an anonymous location. FAIL2 means there is an input or processing error. Check file syntax, identifiers, versions and duplicate records. Read `WARNINGS.md` and `analysis-status.json` before retrying in a fresh directory. A partial match succeeds with warnings. Review `runs.tsv` for missing and unresolved entries before relying on the list.

For local files see [paired atlas imports](atlas-fastq.md). Choose the submitted BAM route when the SRA omitted the barcode read. Confirm the layout before conversion.

## Use a public metadata export

Save [the example EFetch XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id=5778643,5778644,5778645,5778646,5778647,5778648,5778649,5778650,5778651) as `efetch.xml`. These numeric IDs identify SRA experiment records. A single experiment can include several runs. The Java command uses run accessions to select and order the output.

```sh
java -jar omicsmatic.jar srapath locate --input efetch.xml --runs SRR7420408,SRR7420400 --out review
```

Use the installed JAR filename. Omit `--runs` to inspect all runs in the order supplied by the XML. Use a UTF-8, optionally gzip-compressed experiment package set for human samples (taxon 9606). Split large exports into smaller complete documents. Each package requires a single experiment, sample and run set. Each run must have an experiment reference matching the package, an accession unique in the document and an SRAFiles element. All runs undergo structural checks, including unselected runs.

The lookup keeps every eligible version. Each candidate must have the original-file label, the 10X Genomics bam file type, a simple BAM filename, a positive byte count, a version and a 32-digit hexadecimal MD5 value. An exact anonymous alternative must confirm the listed HTTPS location in the public SRA source bucket. The path must match the run, filename and version. The command excludes entries with query strings, private locations or alternative storage formats. It never connects to a storage service, tests object availability or downloads the listed files.

| Output | Interpretation |
| --- | --- |
| `locations.tsv` | One row for each matching version. Byte size and MD5 come from metadata. No payload digest is computed. |
| `runs.tsv` | One row per requested run. Check listed and partial results, absent runs, runs without the original 10x label and candidates missing an anonymous location. |
| `manifest.yaml` | Metadata file digest and recorded counts. Keep the exact input snapshot for reproducibility. |

## Reproduce the comparison

Run [verify.py](srapath/verify.py) with Python 3 and a local JAR. The verifier uses an existing folder containing `study.xml`, `control.xml` and `index.tsv` if available. Otherwise it reads only public NCBI and ENA metadata into temporary storage. The checks use sorted records so server-side row reordering has no effect.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

For [GSE116222](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116222), nine locations agreed with the anonymous alternatives for SRR7420400 through SRR7420408. All nine run and experiment pairs matched the [ENA project index](https://www.ebi.ac.uk/ena/browser/view/PRJNA477814). The [control experiment](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id=8689775) supplied 16 runs with four original FASTQ files per run. It correctly returned SKIP3. A mixed selection retained the requested order and reported the absent run.

**Limits.** The metadata confirms the published series and listed locations. It cannot determine which runs required barcode recovery or whether a specific run used the historical command. The Windows SRA Toolkit 2.11.0 launcher returned exit 78 during local configuration. Live historical resolution was skipped. This Java operation needs no toolkit or credentials. It covers no conversion, barcode processing or read analysis.
