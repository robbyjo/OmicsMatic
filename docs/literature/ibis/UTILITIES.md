# IBIS maps, kinship and segment comparisons

## Prepare a genetic map

```sh
omicsmatic ibis add-map --markers input.bim --map-list maps.txt --unit cm --out map-output
omicsmatic ibis map-length --markers map-output/mapped.bim --unit cm --out span
```

Each line of `maps.txt` names a file relative to the list or by absolute path. Alternatively use `--map` for one HapMap file. The four whitespace-separated input columns give chromosome, base-pair position, rate and cumulative genetic position in cM. Each file starts with a header unless `--map-header false` is set. Match the genome assembly. The Perl utility removes the optional `chr` prefix from map chromosomes and looks up PLINK codes literally. Use PLINK codes such as `22`. [Original mapping utility](https://github.com/williamslab/ibis/blob/664c53088181dd4b5b1b246a9ab69456d42b202c/add-map-plink.pl)

The output is `mapped.bim` for six-column BIM input or `mapped.map` for four-column MAP input. Row order is preserved. Keep the corresponding BED and FAM with the mapped BIM. The default genetic unit is Morgans. Select `--unit cm` for centimorgans. In-range markers are linearly interpolated between adjacent reference positions. An exact match to duplicated coordinates uses the first map row. A later interpolation uses the last duplicate as its left boundary. For markers outside the map the historical program writes zero for **both the physical and genetic position**. Inspect `outside-map.tsv` before proceeding.

Map length is the sum of the distances from the first to the last physically placed marker per chromosome. `--unit auto` follows the original AWK rule and interprets a total below 100 as Morgans. For a partial panel already in cM, select `--unit cm`. Supply the measured full autosomal map length for genome-wide kinship. [Original map-length utility](https://github.com/williamslab/ibis/blob/664c53088181dd4b5b1b246a9ab69456d42b202c/maplen.awk)

## Calculate kinship

```sh
omicsmatic ibis coefficients --fam cohort.fam --segment-list chromosome-files.txt \
  --map-length-cm 3543.5940 --out kinship
```

Replace the example map length with the measured value for your panel. Use one path per line, or `--segments` for a single file. Inputs may be the original text SEG, little-endian BSEG or the Java detector's headered TSV. Gzip is recognized by content. Each input must use the same FAM ordering. In text, the default infers IID or FID:IID naming from the first sample label. Use `--id-mode iid` for literal individual IDs containing a colon. Binary files declare their name convention.

`coefficients.tsv` reports pairs with at least one called segment, ordered by FAM index. The original seg2coef utility accumulates IBD1 and IBD2 lengths in single precision. Kinship is (IBD1 cM / 4 + IBD2 cM / 2) / total map cM, with 0.00138 added after conversion to float. The IBD2 fraction is IBD2 cM / total map cM. Text inputs supply the printed length. Binary inputs supply two single-precision endpoints whose difference gives segment length. For separate estimates of one and two shared haplotypes, use `--ibd2 true` when calling segments. [Original equations and degree cutoffs](https://github.com/williamslab/ibis/blob/664c53088181dd4b5b1b246a9ab69456d42b202c/seg2coef.cc#L143-L183)

## Measure segment precision and recall

```sh
omicsmatic ibis evaluate --truth reference.seg --calls inferred.seg --overlap 0.5 --out comparison
```

Inputs may be original IBIS SEG, native `segments.tsv`, or tables with `iid1 iid2 chromosome start_cm end_cm`. For ancIBD tables, `iid1 iid2 ch StartM EndM` identifies endpoints in Morgans. Chromosome and sample labels must agree between files. The order of people in a pair may differ. If either file uses family-qualified IDs, supply the matching PLINK pedigree via `--fam cohort.fam`. The command resolves both files against the pedigree and fails on ambiguous or unknown names. Without a pedigree, nonempty inputs with no common pair and chromosome produce a prominent warning.

For recall, find the inferred segment with the largest overlap on the same chromosome and pair and divide that overlap by the reference segment length. Precision reverses the roles. Equality passes the threshold. Any length counterpart may match. Different queries may match the same counterpart. `matches.tsv` gives the source line numbers, endpoints and individual decisions.

`metrics.tsv` gives segment-count fractions and fractions weighted by the full length of each passing query. Empty denominators give `NA`. Bins are [5,6), [6,8), [8,12) and [12,∞) cM. Exactly 12 cM enters the last bin. A segment below 5 cM can still match a segment from the other set. P078 describes a 50% overlap, with length-based wording and reported sensitivity values consistent with segment counts. The exact historical empirical scoring code was unavailable. [Study evidence](PAPERS.md) · [Released simulation scoring source](https://github.com/hringbauer/ancIBD/tree/master/notebook/simulate)

## Checks on a measured human SNP array

The Java map utilities were compared with the tagged Perl and AWK programs on 693,051 markers across 22 autosomes of the public Armenian array (23 participants). All marker identities, allele fields and physical coordinates agreed. The maximum absolute difference in genetic position was 5.12 × 10⁻¹³ cM. All 12 markers beyond map coverage received zero physical and genetic positions. The total span was 3,543.5940 cM. [Source and comparison](UTILITIES-COMPARISON.json) · [Input recovery](ORIGINAL-REFERENCES.json)

The standalone C++ `seg2coef` and Java produced identical printed values for all 41 observed pairs under default thresholds and all 253 pairs under relaxed thresholds, in both text and binary inputs. The latter contained 4,136 segments and gave 46 pairs a positive IBD2 fraction. These compare numerical implementations; the permissive run was a sensitivity check.

For a separate marker-density experiment, PLINK2 randomly retained 75%, 50% or 25% of the array markers using seed 1078. Every retained BED genotype matched the input. At 25% density, 13 of 16 reference segments of at least 12 cM and 6 of 23 in the 8–12 cM bin still had a matching call. All 19 resulting calls matched a full-density counterpart at the directional 50% overlap threshold. The full-density calls provide a concordance reference. The P078 study downsampled sequencing coverage and used curated calls for its empirical benchmark. [All panel counts and comparisons](UTILITIES-COMPARISON.json) · [Private results recovery](UTILITIES-RETENTION.json)
