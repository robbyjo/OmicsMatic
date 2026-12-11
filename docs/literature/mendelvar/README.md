# MendelVar for human GWAS loci

Use `mendelvar overlap` to intersect human GWAS intervals with your own versioned gene and disease annotation table. Use `review` to search specific fields in an overlap table. The `original-overlap` adapter runs the authors’ Python program with a compatible GIGGLE indexer. The `study` command reads the published hypothyroidism workbook and compares its Mendelian flags with optional overlap results. [Native inputs and operations](NATIVE.md) · [Original runtime and dependencies](UPSTREAM.md) · [Hypothyroidism study](PAPERS.md)

**Check the genome build first.** The hypothyroidism workbook uses GRCh38 for the lead variants in Supplementary Table 7 and GRCh37 for the positions in Table 17. The study command joins the tables by rsID. Building the OMIM annotation requires your own authorized access. Supply an appropriately licensed reference for the build and release used in your analysis. [Original software and reference setup](https://github.com/MRCIEU/mendelvar_standalone/tree/3b06b9f957d319f6cf4cfdc8de13a505951e0de2) · [Study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/)

**Missing inputs or software produce SKIP3 (exit 3).** Read `WARNINGS.md`, then restore the named file or supply the compatible Python, pandas, GIGGLE and bgzip installation. If installation is unavailable, retain the skipped status. **Invalid input or an unsuccessful original program produces FAIL2 (exit 2).** Inspect the warning and original process log for the affected field, build or upstream diagnosis. Choose a new output directory for a retry.

## Run a native overlap and search the annotations

The native command takes tab-separated inputs with headers. Coordinates are one-based and inclusive. Record the same build and annotation release in the input rows and command. The release name below is an example to replace with your annotation’s actual version. [Required columns, flanks and file formats](NATIVE.md)

```sh
java -jar omicsmatic.jar mendelvar overlap --intervals loci.tsv --annotations annotations.tsv \
  --genome-build GRCh38 --annotation-version reference-2026-01 --out overlaps
```

Put one literal search term on each line of `terms.txt`. P120 used `thyroid`, `immune` and `immuno`. Specify the columns containing the descriptions you want to search. For references containing numeric HPO or Disease Ontology identifiers, supply the versioned OBO file for each ontology. The reader can then search the term names and definitions associated with those identifiers. The command retains matching input rows in `selected.tsv` and reports which fields and terms matched in `keyword-matches.tsv`.

```sh
java -jar omicsmatic.jar mendelvar review --input overlaps/disease_overlap.txt \
  --genome-build GRCh38 --annotation-version reference-2026-01 \
  --fields disease_name,disease_description,hpo,do --keywords terms.txt \
  --hpo-obo hp.obo --do-obo doid.obo --out reviewed
```

The validation used the Human Phenotype Ontology Consortium’s 2025-10-22 release and the Human Disease Ontology’s 2025-10-31 release. The authors did not report the ontology releases used in their original analysis. Restore the unmodified versioned files for the project comparison. [Ontology references and restoration](ONTOLOGY-REFERENCES.json) · [Human Phenotype Ontology Consortium](https://doi.org/10.1093/nar/gkt1026) · [Disease Ontology](https://doi.org/10.1093/nar/gkad1051)

## Run the original overlap workflow

Supply the assembly-specific MendelVar reference tree, four-column headerless interval file prepared for that original workflow, and compatible Linux runtime. The native and upstream entry points document their respective input conventions in `--help`.

```sh
java -jar omicsmatic.jar mendelvar original-overlap --intervals study-giggle.tsv \
  --reference /path/to/authorized/reference --assembly GRCh38 --python /path/to/python \
  --bin-dir /path/to/bin --out original
```

## Review the hypothyroidism study

```sh
java -jar omicsmatic.jar mendelvar study --workbook P120.xlsx --out published
```

Add `--compare disease_overlap.txt` to compare locus–gene pairs against the Mendelian evidence in Table 17. That worksheet selects genes supported by at least two mapping methods. The complete set of single-method MendelVar results has a different denominator. The public GWAS summary statistics exclude 23andMe. [Study and workbook](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/) · [Public GWAS release](https://www.ebi.ac.uk/gwas/studies/GCST90572791)
