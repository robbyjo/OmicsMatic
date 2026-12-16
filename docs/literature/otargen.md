# IBDVerse and otargen colocalization comparisons

[The R043 study](https://www.nature.com/articles/s41586-026-10627-z) used otargen 1.1.5 to retrieve molecular QTL colocalizations for inflammatory bowel disease, Crohn's disease and ulcerative colitis on 22 January 2025. [Open Targets retired the original Genetics API](https://community.opentargets.org/t/open-targets-genetics-will-be-deprecated-on-9-july-2025/1796). The Java command downloads the [authors' actual archived export and three interval files](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/tree/da2d09ca13e3c468807719877d899327518b0522/data) or accepts equivalent local tables.

```sh
java -jar omicsmatic.jar otargen fetch --out snapshot
java -jar omicsmatic.jar otargen compare --input snapshot/data/all_otg_ibd_colocs.txt --regions snapshot/data --out repeated
```

**Check warnings before reuse.** Exit 3 (SKIP3) means an input or the public archive could not be reached. Restore the four files locally and run `compare`. Exit 2 (FAIL2) means a checksum, row or argument failed validation. Check the study commit, region boundaries, variant format and H4 range. Always use a fresh output directory.

## Interpreting the output

The four SHA-256 checks in `fetch` bind the results to the same study commit. No query list or sample information is sent. The historical [otargen implementation](https://github.com/cran/otargen/blob/ec0055501bcfd87e6e7370d7216857823e51dce2/R/colocalisationsForGene.R) rounds numeric values to two decimals. In this export `Gene_symbol` contains Ensembl identifiers and `Molecular_trait` contains symbols. Preserve the original spelling of the fields. Additional required columns are `Study`, `Trait_reported`, `Lead_variant`, `Tissue`, `Source` and `H4`. Use tab-separated records and lead identifiers in CHR_POS_REF_ALT format. Positions must match the region assembly.

* Supply only the three relevant traits. The [authors' helper](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/blob/da2d09ca13e3c468807719877d899327518b0522/qtl_plot/helper_functions.R) maps labels containing Ulcerative to UC and Crohn to CD, with IBD as the default. Use the matching `IBD_regions.txt`, `UC_regions.txt` and `CD_regions.txt`. The columns used are chr, pos, loci_ID, Signal, Phenotype, start and end.
* `mapped.tsv` reports **all** inclusive interval matches in input and region order. Repeated rows and multiple matches are intentional. `unmapped.tsv` lists input rows outside all applicable intervals. `hits.tsv` keeps H4 strictly above 0.75. `genes.tsv` lists distinct passing Ensembl identifiers in first occurrence order.
* `nearest.tsv` separately applies the paper's closest-signal description within the supplied regions. Distance is the absolute difference between the lead position and the signal's pos field. All equally close passing hits are retained. Review ties before counting loci.
* `top.tsv` follows the [plotting script](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/blob/da2d09ca13e3c468807719877d899327518b0522/qtl_plot/read_colocs.R). It uses stable descending H4 order over all mapped records, first retaining one row per locus and then one per Ensembl gene. This selection has no H4 cutoff.

## Verification

Run from this directory with Python 3.11 or newer and R with dplyr, readr and tidyr. Choose fresh work and receipt paths.

```sh
python otargen/verify.py --java /path/bin/java --jar omicsmatic.jar --rscript /path/bin/Rscript --work verify-otar --receipt otar.json --fetch
```

The verifier uses the original R functions and checks the Java download against the study files. The public table already starts at H4 = 0.76. A separate fixture tests the threshold, inclusive boundaries and overlapping regions. This comparison cannot recover unrounded posteriors, unreported queries or the retired service's complete response set.
