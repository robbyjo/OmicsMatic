# Confidence and direction in the P169 human regulon annotations

The colorectal-cancer paper listed 208 prioritized gene symbols in its Figure 4 source data. The historical identifier lookup resolved 205. We checked which of those genes appear as a regulator, target or both in the two signed human DoRothEA tables. The study used prior evidence to annotate genes. A regulatory edge alone does not establish a colorectal-cancer risk mechanism. [Study](https://doi.org/10.1038/s41588-024-01900-w) · [Figure 4 identifier ledger](../omnipath/P169-QUERY-RESOLUTION.tsv)

Both upstream tables have one row per TF→target pair and a sign for its mode of regulation. The global resource incorporates expression evidence from normal tissues and the pan-cancer resource incorporates expression evidence from tumors. Each cutoff below is cumulative. For example, D retains grades A through D. The authors’ oncoEnrichR wrapper default was D. The paper does not specify the cutoff used for its figure. [Human global resource](https://saezlab.github.io/dorothea/reference/dorothea_hs.html) · [Human pan-cancer resource](https://saezlab.github.io/dorothea/reference/dorothea_hs_pancancer.html) · [Original wrapper](../omnipath/P169.md)

| Cutoff | Global pairs touching the query | Pan-cancer pairs touching the query | Global pairs with both ends in the query | Pan-cancer pairs with both ends in the query | Both-endpoint pairs shared across resources |
|---|---:|---:|---:|---:|---:|
| A | 656 | 646 | 19 | 16 | 16 |
| B | 688 | 674 | 19 | 16 | 16 |
| C | 908 | 834 | 22 | 16 | 16 |
| D | 1,703 | 1,805 | 32 | 26 | 26 |
| E | 7,842 | 5,100 | 69 | 48 | 45 |

At cutoff D, the global table annotates 102 of 205 genes and the pan-cancer table annotates 109. Among pairs with both endpoints in the query, the global table gives 27 positive and 5 negative signs. The pan-cancer table gives 22 positive and 4 negative signs. All 26 pan-cancer pairs also appear in the global table with the same sign and grade. Adding grade E increases the union to 72 directed pairs. Of those pairs, 45 appear in both resources and have matching signs. These counts describe the signed DoRothEA tables. The paper’s historical global reporting table combined sources and omitted signed modes. [Complete counts, overlap and hashes](CONFIDENCE-SENSITIVITY.json) · [Historical tables and figure](../omnipath/P169.md)

Repeating the calculation with all 208 symbols as printed leaves the sets of both-endpoint pairs unchanged at every cutoff. At E, using the resolved list yields 10 fewer touching pairs in the global resource and 3 fewer in the pan-cancer resource. The JSON retains the two query definitions separately. [Sensitivity results](CONFIDENCE-SENSITIVITY.json)

## Reproduce

Use the exact canonical human TSV exports specified by SHA-256 in the report. Both correspond to the Bioconductor 1.16.0 data objects. The comparator accepts gzip-compressed exports and checks decompressed hashes. From the project root run the following command.

```sh
python3 -B tools/literature/dorothea/confidence_sensitivity.py --ledger docs/literature/omnipath/P169-QUERY-RESOLUTION.tsv --human-global human-global.tsv --human-pancancer human-pancancer.tsv > confidence-sensitivity.json
```

An independent R check loaded the two original R data objects and compared 270 values, including all confidence cutoffs, query definitions, signs and directed-pair overlaps. All 270 agreed using R 4.6.2 and jsonlite 2.0.0.

```sh
Rscript --vanilla tools/literature/dorothea/confidence_check.R docs/literature/omnipath/P169-QUERY-RESOLUTION.tsv dorothea_hs.rda dorothea_hs_pancancer.rda confidence-sensitivity.json
```

The public report contains aggregate counts. The package authors specify academic use for the underlying compiled resource. [Resource usage terms](https://saezlab.github.io/dorothea/index.html)
