# Human DoRothEA reference data and retrieval checks

P169 used previously reported human TF–target interactions to annotate genes associated with colorectal cancer risk. The analysis drew on DoRothEA and OmniPath, including evidence from literature, binding sites, motifs and expression networks. The paper does not identify a DoRothEA package version or a TF activity scoring method for this step. The controls here verify retrieval from two source regulon tables. The separate historical oncoEnrichR comparison covers the paper’s report conventions. [P169 methods](https://doi.org/10.1038/s41588-024-01900-w) · [DoRothEA resource publication](https://doi.org/10.1101/gr.240663.118)

## The two human collections

The study-era reference is Bioconductor 3.19, `dorothea` 1.16.0, commit `2ec02fd85a92889706e8aba38a6d7c28f10aeac5`. The original R objects encode a TF symbol, an empirical confidence grade, a target symbol and a regulatory direction (`mor`). A is the highest grade and E the lowest. Each table integrates several evidence sources. The global edition includes regulatory interactions inferred from GTEx expression. The pancancer edition uses TCGA expression for this component. [Original package contents](https://github.com/bioc/dorothea/tree/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/data) · [Source definitions](https://github.com/bioc/dorothea/blob/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/R/data.R)

| Collection | R object | TFs | Distinct targets | Directed rows | Positive | Negative |
|---|---|---:|---:|---:|---:|---:|
| `human-global` | `dorothea_hs` | 1,333 | 20,295 | 454,504 | 410,583 | 43,921 |
| `human-pancancer` | `dorothea_hs_pancancer` | 1,344 | 20,582 | 213,230 | 190,887 | 22,343 |

| Exact grade | Global rows | Pancancer rows |
|---|---:|---:|
| A | 5,434 | 5,283 |
| B | 974 | 1,096 |
| C | 6,815 | 5,210 |
| D | 15,863 | 25,656 |
| E | 425,418 | 175,985 |

These counts come directly from the pinned R objects. The release’s global help page still describes 486,676 interactions. Each measured object has unique directed TF–target pairs, one literal A–E grade per row and only +1 or −1 modes. No fields were missing. Both original Git blobs are identical across Bioconductor 3.17, 3.18, 3.19 and 3.24. The authors’ earlier v1.0.0 tag supplies a different global object and predates the paired pancancer object. [Global help page](https://github.com/bioc/dorothea/blob/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/man/dorothea_hs.Rd) · [Bioconductor 3.24 data](https://github.com/bioc/dorothea/tree/35cf30e7fea7f3a9026f06e4d200eac50278608e/data) · [Author v1.0.0 data](https://github.com/saezlab/dorothea/tree/870aaf27c36d39814a7e04bd5dd501e1445e541b/data)

## Academic data access and restoration

**The authors restrict use of the complete data to academic purposes.** The package declares GPL-3 plus its license file. The README separately explains that some contributing databases, mainly TRED, restrict commercial use. The authors offer a filtered nonacademic branch with different contents. Users should select data appropriate for their use. The public project includes scripts, aggregate checks and checksums. The institution’s private archive holds the original R objects, their corresponding TSVs, package description, README and license. [Full data use notice](https://github.com/bioc/dorothea/blob/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/README.md#license) · [Package license](https://github.com/bioc/dorothea/blob/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/LICENSE) · [Authors’ nonacademic branch](https://github.com/saezlab/dorothea/tree/de995fc9581aef83cf94c3776c8d1fdf63d4322a)

For an academic environment with Python 3 and base R, run the following from the project root. The first command retrieves the pinned public originals and validates the Git blobs, byte lengths and SHA-256 checksums. The second form restores the same seven objects from the institutional archive. It requires a Google Cloud CLI identity with read access to the recorded generations. Each command writes into a private directory.

```sh
python3 tools/literature/dorothea/reference_assets.py fetch /private/path/dorothea
python3 tools/literature/dorothea/reference_assets.py restore /private/path/dorothea \
  --manifest docs/literature/dorothea/REFERENCES.json
```

The generation manifest records the exact bucket object, generation, CRC32C, SHA-256, size, source URL and full-content readback result for every file. Each TSV uses the original row order, UTF-8, LF delimiters, and the four columns `tf`, `confidence`, `target`, `mor`. [Archive manifest](REFERENCES.json) · [Native command and recovery guidance](NATIVE.md)

## Independent comparison using the P169 gene list

The original R control loaded each upstream R object and selected rows by exact gene symbol and cumulative grade. Three published Figure 4 symbols lacked a resolved identifier, leaving 205 distinct query symbols from 208 entries. For every cutoff, the two programs agreed on the complete ordered annotation table, the signed counts at each grade, and the per-gene coverage, role, and distinct-neighbor counts. Across the ten runs, all 30 TSVs were byte-identical after normalizing record line endings. Both C-cutoff tests read gzip-compressed input in Java. Assigning the global canonical data to the pancancer context produced exit 2, an actionable warning naming the correct context, and no annotation table. [P169 public symbol ledger](../omnipath/P169-QUERY-RESOLUTION.tsv) · [Packaged comparison and reproducible output hashes](REFERENCES-QUALIFICATION.json)

| Cumulative cutoff | Global, either endpoint | Global, both endpoints | Pancancer, either endpoint | Pancancer, both endpoints |
|---|---:|---:|---:|---:|
| A | 656 | 19 | 646 | 16 |
| B | 688 | 19 | 674 | 16 |
| C | 908 | 22 | 834 | 16 |
| D | 1,703 | 32 | 1,805 | 26 |
| E | 7,842 | 69 | 5,100 | 48 |

To repeat the comparison, use Python 3.11 or later, base R, Java 21, a packaged JAR, and a fresh private work directory. Set `JAR_SHA256` to the SHA-256 of the artifact being verified. The receipt records its identity and the R and Java versions.

```sh
python3 tools/literature/dorothea/reference_compare.py \
  --resources /private/path/dorothea \
  --ledger docs/literature/omnipath/P169-QUERY-RESOLUTION.tsv \
  --jar /path/to/omicsmatic.jar --jar-sha256 "$JAR_SHA256" \
  --work /private/path/comparison --receipt /private/path/comparison.json
```
