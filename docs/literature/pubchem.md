# Check compound annotations against PubChem

**Start with `WARNINGS.md` and the `status` column in `audit.tsv`.** A match means the supplied text, formula and mass agree with a particular database record under your chosen settings. It cannot establish a unique chemical identification or the source of a specimen.

## Run an offline audit

Use UTF-8 TSV with these five headers. Give every observation a unique `row_id`. The same CID may occur in many rows.

```tsv
row_id	cid	name	formula	mass
example	7470	4-methylbenzoic acid	C8H8O2	136.05243
```

Save the table as `data.tsv`. For this example, download [properties](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/7470/property/Title,MolecularFormula,MonoisotopicMass,ExactMass,MolecularWeight,IUPACName/JSON) to `records/properties.json` and [synonyms](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/7470/synonyms/JSON) to `records/synonyms.json`. The optional [full PUG View record](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/7470/JSON) goes in `records/taxonomy/7470.json`. Use a new output directory each time.

```sh
java -jar omicsmatic.jar pubchem --input data.tsv --reference records --mass monoisotopic --ppm 5 --out audit
java -jar omicsmatic.jar pubchem --input data.tsv --reference records --mass monoisotopic --ppm 5 --taxonomy true --out sources
```

For an **explicit public lookup**, replace the reference directory with `live`. Only valid numeric CIDs leave the computer. They disclose which compounds you are looking up. Use local records if that list is sensitive. Add `--snapshot true` to retain the merged tables and any requested PUG View records. Reuse them with `--reference downloaded/records`. The manifest records request URLs, UTC times and response hashes. Live records may change.

```sh
java -jar omicsmatic.jar pubchem --input data.tsv --reference live --snapshot true --mass monoisotopic --ppm 5 --taxonomy true --out downloaded
```

The Java client requests at most 32 CIDs per [PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) batch, one request at a time. Limit live taxonomy review to 32 distinct CIDs per invocation. Each needs a full [PUG View](https://pubchem.ncbi.nlm.nih.gov/docs/pug-view) document. Use one record per CID in each JSON table and keep each file under 64 MiB.

## Interpret the rows

- `MATCH` requires three positive checks. Name matching uses the title, IUPAC name, then synonyms, ignoring case and collapsing whitespace. Punctuation, stereochemistry and word order matter. Formula comparison removes whitespace only. The optional list name and source annotations never rescue a mismatch.
- `REVIEW` means at least one known disagreement. Before changing any record, check the reported name, formula, ion form, units, precision and mass definition. For neutral compound masses choose `monoisotopic`, `exact` or `average` for the PubChem fields `MonoisotopicMass`, `ExactMass` or `MolecularWeight`. Signed ppm equals one million times the observed minus reference difference divided by the reference. The absolute tolerance is inclusive. There is no automatic adduct correction.
- `INCOMPLETE` means a check is missing and there is no known disagreement. Use blank fields or `NA` for missing measurements. A missing synonym record leaves an unrecognized name undecided.
- `INVALID_CID` preserves the original spelling. Check for padding or accidental formatting. Only one to ten ASCII digits with no leading zero qualify. `NO_RECORD` means the requested CID lacks a property record in this reference. Check database coverage.
- **SKIP3** means restore a missing file, use an offline snapshot or retry the unavailable service later. **FAIL2** means correct the inputs, options or malformed response. On either exit, discard the failed attempt and retry in a fresh directory. A successful audit may still contain unresolved rows.

With `--taxonomy true`, inspect `taxonomy.tsv` for sections and external tables, `sources.tsv` for their references and `organisms.tsv` for explicit Natural Products links in the record description. Read the cited databases and [Taxonomy section](https://pubchem.ncbi.nlm.nih.gov/compound/7470#section=Taxonomy) for the complete context. These examples are incomplete. A missing link cannot rule out a species. No geographic, dietary or fossil-source attribution is calculated.

## Check the P014 supplements

The [metabolomics methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/#Sec22) describe checks against multiple chemical databases. The [source review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/#Sec25) involved additional manual interpretation. The [catalog](catalog-20261225-r3/README.md) keeps both observations. This audit covers the PubChem steps only.

1. Save the eight workbooks using the URLs and filenames under `workbooks.sources` in [RESULTS.json](pubchem/RESULTS.json). Respect the source terms. The [extractor](../../tools/literature/pubchem/p014.py) verifies every SHA-256 and selected worksheet before writing a new TSV.
2. Read column C for the CID, F for the reported “PMID Name”, H for the formula and I for “Molecular Weight”. The extractor retains the other name, source and candidate fields for review. It preserves repeated annotations and the original row numbers.
3. Run the following from the project root with Python 3 and Java 17 or later. The [independent comparator](../../tools/literature/pubchem/compare.py) checks the status, all three field decisions and the signed ppm for every input row. The example queries the current public database. To repeat a frozen audit, use a saved reference directory and omit `--snapshot true`.

```sh
python tools/literature/pubchem/p014.py workbooks p014.tsv
java -jar omicsmatic.jar pubchem --input p014.tsv --reference live --snapshot true --mass monoisotopic --ppm 5 --out checked
python tools/literature/pubchem/compare.py p014.tsv checked/records checked --mass monoisotopic --ppm 5
```

The 25 December 2026 check used **5 ppm as an analysis choice**. The article did not specify that tolerance, the PubChem mass field or a database release. The 900 rows include 548 distinct valid CIDs. Four rows contain the paper’s example CID 7470. Its PUG View record points to four sources and links two organism examples in the description.

| Mass field | Matched | Review | Incomplete | Invalid CID |
| --- | ---: | ---: | ---: | ---: |
| Monoisotopic | 802 | 88 | 9 | 1 |
| Exact | 802 | 88 | 9 | 1 |
| Average molecular weight | 0 | 890 | 9 | 1 |

At this tolerance, average molecular weight disagreed on every comparable row despite the worksheet heading. With monoisotopic mass, 41 names, 13 formulas and 45 masses disagreed, with overlap. Review these records before attributing disagreements to the study. The invalid CID contains two trailing nonbreaking spaces. No name-based substitution or identifier repair was applied.
