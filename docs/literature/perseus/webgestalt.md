# WebGestalt enrichment from a ranked list

Use a complete, signed gene ranking and a local collection of gene sets. This
command tests whether set members cluster near either end of the ranking.
It implements the weighted pre-ranked GSEA operation used in the proteomics
methods of [P020](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/#Sec17).
The [catalog](../catalog-20261225-r16/README.md) records WebGestalt as the
provider and GSEA as the method for the same analysis.

**Check identifiers and scores first.** Supply a UTF-8 tab-separated file
with a header, one unique `gene` per row and a finite numeric `score`.
Change the column names with `--id-column` and `--score-column`. In the
tab-separated GMT file, give each set a unique name, a description and its
members, one member per field. Use exactly the same case and ID system in
both files. Resolve aliases and protein-to-gene mappings before running.

```sh
java -jar omicsmatic.jar perseus webgestalt --input ranks.tsv --gmt sets.gmt --seed 7 --permutations 1000 --out native
java -jar omicsmatic.jar perseus webgestalt --input ranks.tsv --gmt sets.gmt --engine webgestaltr --rscript Rscript --permutations 1000 --out upstream
```

The first command runs entirely in Java. Choose a signed 64-bit seed.
The second requires [WebGestaltR 1.0.1](https://cran.r-project.org/package=WebGestaltR)
and its dependencies in the R library used by `Rscript --vanilla`. Pass an
absolute executable path if needed. It calls `swGsea` locally on numerical scores
and memberships, with synthetic identifiers. It sends no measurements to a
website. Its random permutations vary from run to run. Omit `--seed` and
`--save-permutations` for this engine. The timeout defaults to 600 seconds.
Use `--timeout SECONDS` when necessary.

**Read WARNINGS.md and analysis-status.json.** With **SKIP3**, restore missing
inputs or install the requested runtime where permitted. Leave the analysis
skipped if that is impossible. The adapter never changes engines automatically.
With **FAIL2**, check the message, fix invalid data, options or runtime errors
and use a new output directory. Failed analyses leave no result tables.

## Interpret a run

* `ranking.tsv` orders scores from high to low. Ties retain input order and
  can change the enrichment peak. Do not filter the list by significance.
* `sets.tsv` shows unique membership, duplicate entries removed, overlap and
  exclusions. Limits apply to matched IDs, inclusive from `--min-size 10` to
  `--max-size 500` by default. The minimum allowed is 3. A set covering every
  row is excluded. Java needs one eligible set and WebGestaltR needs two.
* `results.tsv` reports signed enrichment (ES), normalized enrichment (NES),
  nominal P, pooled FDR and the first rank with maximal absolute deviation.
  A positive ES favors the high end. `pass` uses FDR strictly below 0.05.
  For exact leading identifiers and ranks use `leading.tsv`. It lists hits
  through the positive peak or from the negative trough onward. Java derives
  these IDs for both engines and checks every external peak against the R
  running sums. The inline list is for display and uses semicolon separators.
* Java can write one permutation of one-based row numbers per line with
  `--save-permutations yes`. Use this for small audits. The file can be large.
  The limits are 10 million set-by-draw entries and 500 million rank-by-draw
  entries. The R adapter additionally limits the dense set matrix to 10 million
  entries.

Hits increase the running sum in proportion to absolute score (exponent 1).
Misses have equal negative weight. Zero total observed hit weight fails.
Each of 1,000 default draws moves memberships under one shared shuffle,
holding the scores fixed. Java uses Fisher–Yates with `SplittableRandom`.
An all-zero hit mass in a null draw gives a zero score and a warning.

Following the [WebGestaltR wrapper](https://github.com/cran/WebGestaltR/blob/86ee6c261267a33903a199737d7fbcb8f5d9616d/R/swGsea.R)
and [scoring implementation](https://github.com/bzhanglab/webgestalt_rust/blob/6f5f8fac237417a4f5a2a09ce3ebf2e59e14a30c/webgestalt_lib/src/methods/gsea.rs),
nominal P is the fraction of same-sign null scores at least as extreme.
The normalization uses separate positive and negative mean magnitudes with
the upstream offsets of 0.000001. Zero enters both means and the nonnegative
nominal tail. FDR compares the pooled normalized null tail fraction with the
observed tail fraction on that side and is capped at one.

**A reported zero can reflect insufficient draws.** In particular an empty
same-sign null sample can yield a zero P by convention. Increase the draw
count and check warnings before interpreting a low P or FDR.

## Check on P020

**This is an exploratory reconstruction.** The historical website version,
gene mapping, exact P field, collection release and random draws are unknown.
Proteome run 33 is absent. The separately deposited phosphoproteomics file
was excluded. No spectrum search or identification is performed.

The [DIA ranking](dia-ranks.md) uses the 11 available columns for preparation,
then compares TMX minus CTR at seed 7 with exhaustive balanced permutations.
The score is log2 difference times ordinary P as one interpretation of the
published rule. A smaller P reduces the magnitude at fixed difference. The
verifier drops empty gene fields and semicolon lists and averages the remaining
group scores per symbol. Equal averages retain first occurrence in the DIA
ranking. It uses the human Hallmark collection in msigdbr 7.5.1 with exact
gene symbols. See [MSigDB attribution and terms](../msigdbr/ATTRIBUTION.md).

Of 7,025 retained groups, 788 had multiple symbols and one had an empty
field. The 6,236 mapped groups gave 6,231 genes, of which 2,200 appeared in
at least one set. Duplicate memberships were counted once. Of 50 sets, 49
met the overlap limits. The remaining set had six hits. Java and WebGestaltR
agreed on every eligible peak and differed by less than 5 × 10⁻¹⁶ in ES.
At seed 7, three sets passed the Java FDR threshold with 1,000 draws.
The same three passed with 10,000 draws.
The zero nominal P values for these sets reflect finite sampling. These
checks establish numerical behavior under the stated choices only.

To repeat the checks, use the two [pinned study inputs](dia-ranks.md#reproduce-the-checks)
plus `refs/H.tsv` from the [human Hallmark export](../msigdbr/NATIVE.md).
With the [archived source](https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz)
in the current directory, prepare it locally as follows.

```sh
Rscript --vanilla tools/literature/msigdbr/export_7_5_1.R msigdbr_7.5.1.tar.gz human
java -jar omicsmatic.jar msigdbr --bundle human --category H --out refs/H.tsv
```

The [recorded comparison](webgestalt.json) lists the SHA-256 values.
Use Python 3.14, NumPy, SciPy, openpyxl, Java 17 or later and R with
WebGestaltR 1.0.1. Keep intermediate study files local.

```sh
python -B docs/literature/perseus/verify_webgestalt.py --java java --jar omicsmatic.jar --source refs --rscript Rscript --extended --out check-sets
```

The [verifier](verify_webgestalt.py) compares deterministic observed scores
and peak ranks to the real package. It also supplies the same 1,000 Java
shuffles to an [independent R calculation](webgestalt_reference.R) for a
six-set, 16-row control, checking ES, NES, P, FDR, peaks, leading IDs and
threshold decisions. With `--extended`, it repeats this independent calculation
for the 49 matched study sets and checks a 10,000-draw Java run. The four
numerical fields agreed exactly under shared draws in both controls. Omit
`--extended` for a shorter run with less memory and disk use. Random inferential fields from the upstream package
are checked for validity and may differ between runs.
