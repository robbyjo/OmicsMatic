# BiocGenerics method dispatch

`biocgenerics sort-original` calls the original R generic on a vector. `biocgenerics organism-original` calls the organism generic on an Ensembl annotation database. Both default to BiocGenerics 0.32.0, the edition named in P227. Select a local R interpreter with `--rscript` and a package library with `--r-library`. The Ensembl method also requires ensembldb. [Historical runtime installation](ORIGINAL.md) · [BiocGenerics source](https://github.com/Bioconductor/BiocGenerics/tree/cfeec60e034291e1b72afa684658a134e0528112)

```sh
omicsmatic biocgenerics sort-original --values ids.tsv --type integer --na-placement last --out ordered-ids
omicsmatic biocgenerics sort-original --rds my-factor.rds --decreasing true --out ordered-factor
omicsmatic biocgenerics organism-original --ensdb EnsDb.Hsapiens.v99.sqlite --out organism
```

For TSV input, place one observation per row under `value`. Optional columns are `name` and `is_na`. Mark an R missing value with `is_na=true`. With character input, the literal text `NA` and `is_na=false` denotes the two-letter string. Select `--type character`, `integer` or `double`. A trusted local RDS preserves names, factor levels and the run-length encoded `Rle` class. Choose `--na-placement drop`, `first` or `last`. The output includes the sorted R object, a TSV display and an edition/locale record in `dispatch.tsv`.

In P227 the authors called AnnotationHub. Tracing that package found two internal calls to BiocGenerics sort while ordering resource identifiers. The additional organism operation exposes the method registered by ensembldb on an EnsDb object. On the human Ensembl 99 reference it returns `Homo sapiens`. [Observed method calls](ORIGINAL-GENERICS.json) · [Study guide](PAPERS.md)

**Read `WARNINGS.md` for the action to take.** SKIP3 identifies a missing input, interpreter, package or requested edition. Supply the named prerequisite and rerun in a new directory. FAIL2 identifies an invalid vector, unsupported dispatch or R error. Inspect `original.log` and correct the input. Set `--version any` to select your installed package explicitly. The run records its actual version.
