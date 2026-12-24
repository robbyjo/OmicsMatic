# Pick a VEP annotation in Java

Use `vep-tools --select pick` to choose among **complete, ordered VEP annotations** on a VCF row. For example, [P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) reports one annotation per variant using VEP 87 and `--pick`. The following command applies the release 87 selector to previously generated annotations.

```sh
java -jar omicsmatic-0.4.1.jar vep-tools --select pick --release 87 \
  --input full.vcf.gz --group variant --lengths lengths.tsv --out picked
```

**Check the annotations before running.** Use a VCF with the full original CSQ set in the order supplied to the picker. An input already narrowed to a worst, canonical, picked or coding-only record cannot recover other candidates. This command needs only Java. Use [the original annotation workflow](../vep-tools.md) when new predictions are needed. See [other selectors](vep-select.md) for all minimum-rank ties and fixed transcript assignments.

## What competes

| `--group` | Ensembl selection method | Competition within a VCF row |
| --- | --- | --- |
| `variant` (default) | `pick` | All overlaps across all alternate alleles |
| `allele` | `pick_allele` | One group per ALT number |
| `gene` | `per_gene` | Transcripts of each exact gene across all ALTs |
| `allele-gene` | `pick_allele_gene` | Transcripts of each exact gene and ALT number |

Gene modes pass non-transcript features through separately. Other modes include them in the competition. The program uses `ALLELE_NUM` as an unambiguous alternate key. Require one distinct source allele per ALT number. Verify any splitting, normalization or allele trimming beforehand. Input row identity is preserved even if coordinates repeat. Output follows CSQ order, including between groups where Perl hash iteration does not guarantee an order.

By default a canonical noncoding annotation can beat a protein-coding one. Use `--coding-only yes` for an explicit prefilter to protein-coding transcripts, which also drops non-transcript features. This changes the competition.

## Ranking

Supply `--release` explicitly. A conflicting VEP header fails. Check provenance separately if the header is absent. The Java implementation uses the following defaults from the pinned release branches. The [source inventory and comparison results](vep-pick/RESULTS.json) identify each exact commit.

| Release | Criteria in priority order |
| --- | --- |
| 87 | canonical, appris, tsl, biotype, ccds, rank, length, ensembl, refseq |
| 101, 105, 106, 107, 108 | Same order as 87, followed by mane |
| 109, 111, 115 | mane_select, mane_plus_clinical, then the 87 order |

The release 105 list of valid options puts MANE first, but the [default](https://github.com/Ensembl/ensembl-vep/blob/5aa4f5c8bdcdeb4dc27ba114497601dacdc66e73/modules/Bio/EnsEMBL/VEP/Config.pm#L98) puts it last. Consequence ranks also change between releases. For instance, missense and protein-altering consequences tie in 109 and separate in 111. An explicit `--pick-order` replaces the entire list. Use distinct comma-separated terms from the selected release. Remaining ties favor the first incoming candidate. An earlier loss removes the candidate from subsequent steps.

For an analysis prioritizing severity, use the following form. It retains only the first top-ranked candidate per gene and allele. For all tied coding transcripts use `--select worst` instead.

```sh
java -jar omicsmatic-0.4.1.jar vep-tools --select pick --release 108 \
  --input full.vcf.gz --group allele-gene --pick-order rank --out top-per-gene
```

### Evidence required

* Supply plain or gzip VCF with a CSQ format header naming `Allele`, `Consequence`, `Gene`, `Feature_type`, `Feature`, `BIOTYPE` and `ALLELE_NUM`. Include exact transcript IDs and grouping gene IDs. Preserve complete, unversioned or versioned identifiers consistently. `--original INPUT.vcf` additionally audits variant order, alleles, genotypes and other INFO fields.
* Supply `CANONICAL` as YES or empty, `APPRIS` as P1–P5 or A1–A2, `TSL` as 1–5, and `CCDS` as the feature's identifier. Empty grade fields rank below assigned values. Principal APPRIS grades beat alternative grades. Smaller grades win. The biotype preference favors protein_coding.
* For MANE, supply `MANE_SELECT` and, where relevant, `MANE_PLUS_CLINICAL` with the matching accessions. An empty tag represents absence. Check that the export preserves the original attribute presence. An omitted column cannot prove absence.
* The rank criterion compares the minimum Sequence Ontology rank across all terms joined by `&`. When the order includes rank, all terms must exist in the chosen release. IMPACT is a separate annotation.
* For length, provide `PICK_LENGTH` in CSQ or an exact, release-matched, tab-separated `--lengths` map with header `Feature` and `PICK_LENGTH`. Each mapped feature must occur once. Supply a positive **translatable nucleotide count** for translated transcripts or **spliced transcript length** for untranslated transcripts, including any effective edits. Genomic spans and peptide lengths are unsuitable. Larger lengths win.
* Supply `SOURCE` for mixed caches. For a single known cache only, `--cache-source ensembl` or `--cache-source refseq` can supply the source. It must agree with any populated CSQ source. Later evidence, including length and source, is required only when that comparison is reached.

## Reading the result

**Read WARNINGS.md and analysis-status.json first.** For **SKIP3** restore the identified file, annotation field or missing length and retry in a fresh directory. For **FAIL2** correct the reported input, release, map or option problem. No selection or audit table is admitted on failure. Never treat an unselected allele as evidence of no effect.

`selected.tsv` contains winners and gene-mode pass-throughs. `audit.tsv` also records losses, prefilter exclusions and alternate alleles without annotations. Look up the one-based `winner_index` within the same input row. The criterion records why a candidate lost or which step resolved the selection. `INPUT_ORDER` identifies a final tie. `final_ties` counts the surviving candidates at the end of that group. The manifest records selection counts, the applied order and input checksums.

For P136-style labels, one distinct rsID in `Existing_variation` is retained. With a lookup field but no rsID, the label uses chromosome, position, REF and the selected ALT joined by colons. Multiple distinct rsIDs and missing lookup columns remain unresolved. This is a reporting rule on supplied values. It cannot verify that an rsID matches the intended allele or replace an original dbSNP lookup.

## Study limitations

* P136 Supplementary Table 6 contains 826 observations on 582 variants. All 824 nonmissing consequence strings, including 69 compounds, gave the same minimum rank in the Java implementation and the release 87 table. Two missing strings were left unscored. The rsID column has 810 rsID rows, 14 missing and two other values. The table contains reported outcomes without the full competing annotations, so the original picks remain unverified.
* Supplementary Table 15 includes the 35 release 87 terms plus SO:0002019. TFBS_ablation is labeled MODIFIER there and MODERATE in release 87. Comparing the 595 common term pairs gives four tied ranks and 17 inversions relative to table order. The picker uses [release 87 ranks](https://github.com/Ensembl/ensembl-variation/blob/314c4e3f5708d9060605b7822b5cb8d4d867278c/modules/Bio/EnsEMBL/Variation/Utils/Constants.pm). The supplement's presentation order does not establish a different algorithm.
* [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) describes MANE and then APPRIS or Ensembl for canonical protein-coding transcripts. The stated Ensembl 100 gene regions do not identify the VEP release or the precise fallback order. A sensitivity analysis with `--coding-only yes --group allele-gene --pick-order mane_select,appris,canonical` on an eligible modern annotation compares **overlapping** transcripts only. For a gene-wide assignment, obtain the original transcript map. Do not report the sensitivity analysis as a reproduction.

## Repeat the checks

Use Python 3.11+, a JDK 17+ and Perl with JSON::PP and Digest::SHA. Restore the original bytes from the URLs under `ensembl` and `paper.sources` in [RESULTS.json](vep-pick/RESULTS.json), using the keys as filenames under SOURCES. Use fresh destinations.

```sh
python tools/literature/vep_pick/verify.py --java java --perl perl --jar build/cli/omicsmatic-0.4.1.jar --source SOURCES --out checks
python tools/literature/vep_pick/sources.py --java java --jar build/cli/omicsmatic-0.4.1.jar --source SOURCES --out study.json
```

The offline verifier loads three unmodified selection functions from each hash-checked OutputFactory.pm. Test objects supply attributes, effective lengths and overlap terms. It compares original selections with Java and checks every emitted rank and raw CSQ. Each tested JAR passed 72 combinations across nine releases, four groupings and two orders, covering 168,048 candidate evaluations across repeated synthetic panels. These checks do not run genome annotation, retrieve transcripts or predict biological effects.
