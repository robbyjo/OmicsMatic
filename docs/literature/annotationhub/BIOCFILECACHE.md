# Inspecting a BiocFileCache directory

Use `biocfilecache list` to see which resources an R cache knows about and whether their files are available. Use `biocfilecache resolve` to look up resource IDs. Both commands open the cache index with SQLite's read-only option. They can inspect an AnnotationHub cache on a machine without R.

```sh
omicsmatic biocfilecache list --cache /data/annotationhub --out cached-resources
omicsmatic biocfilecache list --cache /data/annotationhub --name 'annotationhub.sqlite3' --out catalog-entries
omicsmatic biocfilecache resolve --cache /data/annotationhub --rid BFC2 --out cache-path
omicsmatic biocfilecache resolve --cache /data/annotationhub --rids selected-ids.txt --out cache-paths
```

Replace `BFC2` with an ID from your own index. An AnnotationHub ID such as `AH78783` identifies a resource across catalogs. A BiocFileCache ID identifies the entry in a particular local cache. For multiple entries, put one exact BFC ID on each line of the text file. The output follows resource-table order and includes each requested ID once. An exact name can match several IDs.

The `resources.tsv` result contains the resource ID, name, type, original location (`fpath`), local path (`rpath`) and a local availability flag. Web downloads and managed relative copies resolve beneath the supplied cache directory. External local entries retain their recorded paths. A reserved resource can have a path before its payload exists. The manifest records the SHA-256 of the result table. This command reads the five core identity and path fields. The R package also exposes user-defined metadata tables. [BiocFileCache 1.10.2 path implementation](https://github.com/Bioconductor/BiocFileCache/blob/d1d00568528379e66b955dca15c77e1b92797a00/R/sql.R) · [Original R methods](https://github.com/Bioconductor/BiocFileCache/blob/d1d00568528379e66b955dca15c77e1b92797a00/R/BiocFileCache-class.R)

**If a local file is missing, read `WARNINGS.md` and restore the payload before running an analysis that needs it.** A missing index or runtime dependency gives SKIP3. Point `--cache` at the directory holding `BiocFileCache.sqlite`, or use the packaged executable. An unknown ID or unreadable index gives FAIL2. List the available entries, correct the input and retry with a fresh output directory.
