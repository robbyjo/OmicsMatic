# Shimao human mitochondrial lineage review

**Review WARNINGS.md before using any result.** This Java command fits an unrooted maximum-parsimony tree from coded human mitochondrial markers and checks supplied haplogroup labels after the fit. It implements the analytical task in [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/). The original mtPhyl 5.003 executable, custom alignment method, search order and manual refinements remain unverified.

```sh
java -jar "$JAR" shimao tree --calls calls.tsv --labels labels.tsv --out primary
java -jar "$JAR" shimao tree --calls calls.tsv --labels labels.tsv --order descending --out sensitivity
```

## Warnings and input checks

* **Read WARNINGS.md and analysis-status.json.** SKIP3 means supply readable files if permitted, otherwise skip the analysis. FAIL2 means correct the option, accession, input format or output location and try a fresh directory. NO_RESULT means no marker has two states each seen at least twice. No tree or label tables are produced in that case.
* **Several trees can fit equally well.** For more than eight tips, the result is a local optimum. Compare the two orders above before drawing conclusions about a split. The lower score uses fewer changes on the same matrix. Counts from different sample sets cannot be compared this way.
* **Keep unknown calls and labels missing.** Use a period in a field for missing data. The integer 0 is an observed state. A singleton or missing label cannot be checked against other occurrences of itself. The masked-tip check retains all tied states. There is no automatic reassignment or probability of membership.

Both tables use UTF-8, tab-separated columns with a header and one row per accession. The .gz suffix enables gzip. List the same 3–256 unique accessions in each file, in any order. IDs start with a letter or digit and may include letters, digits, underscores, periods and hyphens, up to 96 characters.

| File | First column | Remaining columns |
| --- | --- | --- |
| calls.tsv | accession | Distinct human mitochondrial rCRS positions 1–16569. Use categorical integer states 0–4, consistent within each site, or a period. Do not represent a single deletion as multiple independent changes. |
| labels.tsv | accession | One to 16 named sets of haplogroup labels. Each header starts with a letter and can contain letters, digits, underscores, periods and hyphens. Labels retain punctuation, stars and case. Reserve the vertical bar for reporting ties. |

The analysis sorts accessions lexically. It fits only marker states, withholding all label sets. With up to eight records the algorithm compares all unrooted binary topologies by enumerating smaller trees and optimizing the last insertion. Larger inputs use stepwise addition across all edges and repeated nearest-neighbor interchanges until no strictly improving exchange remains. The first equal-cost alternative in traversal order wins. Each changed state costs one regardless of its numeric code. At a missing tip any state is allowed.

## Reading the output

* tree.nwk contains an unrooted topology without branch lengths. search.tsv gives the initial and final tree lengths in changes and the number of accepted local moves. The arbitrary top node in Newick has no ancestral interpretation.
* sites.tsv reports call counts, informative status and the minimum possible steps at each site, computed as the number of observed states minus one with a floor of zero. Extra steps on this topology are not sufficient to distinguish parallel changes, reversals or measurement error.
* groups.tsv treats each literal group as a binary character. Its split_error counts the fewest known labels that would have to change to separate the group on one edge in either direction. Unknown labels do not contribute. A zero for a singleton provides no independent support.
* tips.tsv lists the least costly labels at the neighboring node when each tip label is hidden in turn. A tested label scores zero if it is among those alternatives and one if it adds a step. NA indicates missing or singleton labels. labels.tsv counts tested tips, ties among them, labels needing an extra step, and the minimum number of changes over the full label set. These are checks on an already fitted tree. They do not evaluate predictions for unseen genotypes.

## Scope of the Shimao comparison

The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) describe HaploGrep2 with PhyloTree Build 17 followed by a tree check in mtPhyl 5.003. The [developers' method description, page 67](https://conf.icgbio.ru/bgrssb2016/wp-content/uploads/sites/34/2021/04/BGRS2008_Proceedings.pdf#page=67) specifies a multistage approach to maximum parsimony. This Java implementation uses its own search, equal costs and a separate assessment of literal labels. It does not emulate the original weighting, manual interpretation, ancestral dating or reference assignment.

The [current](https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/41586_2025_9799_MOESM3_ESM.xlsx) and [earlier](https://pmc-oa-opendata.s3.amazonaws.com/PMC9185412.1/DataSheet2.xls) workbooks yielded 171 paired labels using the [existing crosswalk](haplogrep2/PAPERS.md). Two R+16189 labels changed to B4c1a, two B4a5* to B4a, one B4b1c2 to B4b1 and one B4c1b2b to B4c1b. Of 205 public records, one accession lacked a unique match. Three of 207 current study rows lacked a uniquely linked accession. The 204 matched rows contributed 866 variable positions.

**The nine-position deletion remains unverified.** The HaploGrep 2.4.0 multiple-alignment export failed with a null mutation and an empty output. The comparison uses the extended variant report only. No row explicitly reports all nine deletions at positions 8281–8289. This does not establish absence of the event in the original reads. No deletion was inferred from the revised labels.

The comparison codes in-range reference calls as 0 and reported substitutions A, C, G and T as 1 through 4. Only variable sites enter the primary table. Across 205 reports, 167 insertion tokens were omitted, 426 deletion tokens were masked, and 11 substitutions outside their reported ranges were masked. Eleven reported ranges start at zero. The analysis intersects them with positive coordinates without shifting the reported sites. The sensitivity table excludes those records and retains the same columns. Build 17 versions 2.1.16 and 2.4.0 are comparison choices. P071 does not identify a patch release.

| Analysis | Tips | Informative sites | Score | Equally scoring single swaps | Tested published labels | Ties | Extra step |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ascending | 204 | 411 | 1,227 | 133 of 402 | 142 | 67 | 6 |
| Descending | 204 | 411 | 1,224 | 117 of 402 | 142 | 62 | 2 |
| Positive starts only | 193 | 379 | 1,058 | 123 of 380 | 135 | 61 | 6 |

Neither ordering uniquely supports both R+16189 changes. For one of the two records B4c1a was the only optimal neighboring label. For the other it was one of 70 ties in ascending order and 67 in descending order. The two B4a changes also had ties. The revised B4b1 and B4c1b labels were singletons.

## Reproduce the checks

Java 17 or newer runs the command without external dependencies. The optional comparison uses Python 3.11 or newer with openpyxl and xlrd, curl, R with phangorn 2.12.1 and ape 5.8-1, and the original HaploGrep releases. If installation is unavailable, skip that comparison. Work from the repository root. Set JAR to the absolute path of the OmicsMatic JAR. Create an empty input directory and place the two workbooks and two original releases there under the names and SHA-256 checksums in the [source manifest](shimao/sources.json). Use only the named public human data. The assembler retrieves the [two published deposits](haplogrep2/STUDY-SOURCES.json).

```sh
python3 -B tools/literature/haplogrep2/shimao_sources.py --out input/study
python3 -B docs/literature/shimao/prepare.py --inputs input --classify --out prepared
python3 -I -B docs/literature/shimao/verify.py --prepared prepared --jar "$JAR" --out comparison.json
```

Use a fresh report path. The verifier checks every site score against phangorn, scores each single interchange, and independently evaluates each group, split and tip with conditional integer costs. These checks verify the independent implementation on the pinned inputs. They cannot establish identity with the unavailable historical executable.
