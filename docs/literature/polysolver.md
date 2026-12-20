# POLYSOLVER statistics for human HLA class I

**Research use only. Keep individual files private.** These Java commands start with prepared evidence. Skip raw-read processing, realignment, mutation calling, annotation generation and clinical interpretation. The publication tests use independent controls. No P137 participant results were inferred.

| Message | What to do |
| --- | --- |
| **SKIP3** | Supply a readable, permitted file or skip this operation. |
| **FAIL2** | Check columns, record layout, labels, counts and options. Retry in a new output directory. |
| **NO_RESULT** | Check candidate coverage, pairing, population frequencies or discordant profiles. A successful exit can still withhold the call. |
| **Tied support** | Inspect all alternatives and the original evidence before drawing conclusions. |

Read `WARNINGS.md` and `analysis-status.json` every time. The latter records input hashes. Keep outputs and logs in a private directory. All examples below follow `java -jar omicsmatic-0.4.1.jar`.

## Study scope

The [P137 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/#Sec18) report POLYSOLVER 1.0 for typing and for a separate mutation workflow. The authors pooled fresh frozen whole-genome data by cancer, used unknown ethnicity and compared the resulting profile with matched normal material. Six of 30 cancers had one extra heterozygous locus in the pooled typing. The authors used the more heterozygous profile and checked mutations under both profiles. Two fixed-tissue cases relied on adjacent mucosa. Keep cases with a single input separate. The paper does not settle the comparison resolution or all runtime switches.

The available [software supplement](https://www.nature.com/articles/nbt.3344) supplies numerical code and a different benchmark. The archive does not establish a byte-identical P137 version. The controlled paired study inputs, end-to-end pipeline, independent Strelka2 review and final classifications remain unverified. For separate copy-number analysis see [hla-copy](hla-copy.md).

## Score previously aligned pairs

```text
polysolver type --alignments pairs.bam --frequencies HLA_FREQ.txt --population Unknown --inserts insert.txt --out calls
```

Use SAM or BAM containing prepared allele-specific alignments with adjacent mate records for each candidate. Retain all competing candidates and matching read identifiers across candidates. Use class I names such as `hla_a_01_01_01_01`, Phred+33 SAM quality encoding and substitution-only MD tags. Supply consistent unclipped, ungapped records. The command skips unmatched reads, unmapped mates, cross-reference pairs and insertions or deletions. Inspect exclusion counts. Scoring retains observations in memory.

Use a tab-separated frequency table with headings `Allele`, `Caucasian`, `Black`, `Asian` as in the original file. The labels are historical input keys. Frequencies use the two-field prefix. The original shell driver passes the enabled frequency switch to the numerical calls regardless of its output filename. The default `Unknown` requires positive frequency in at least one column and adds no log prior. A named column requires positive frequency there and adds its log to both passes. The optional histogram starts at `insert_size` with counts in the second column. An absent size contributes zero log weight.

The first pass sums the two mates' quality-based log likelihoods and the insert weight. It uses the release's scale of exp(23), mismatch probability of error divided by three and zero contribution for a Q0 match. The second pass uses the serialized pair components. For base score v shared with a nonzero first-winner score u, it contributes v²/(u+v) plus the insert term when v is nonzero. Otherwise it uses v alone. Only the last repeated identifier in the first winner supplies u.

Check `scores.tsv` before using `winners.hla.txt`. A complete profile needs positive support in both passes for all three loci. Ties use ascending allele names. Extreme magnitudes trigger a warning because the original shell's `sort -n` may ignore exponents. Java orders scores numerically. No additional alleles, phase across loci or confidence estimates are inferred.

## Compare pooled and matched normal profiles

```text
polysolver select --pooled pooled.hla.txt --normal normal.hla.txt --out review
```

Verify case identity manually. Supply two headerless winner files, each with three tab-separated rows containing locus (`HLA-A`, `HLA-B`, `HLA-C`) and two allele names. Check `comparison.tsv` and `selection.tsv` for unphased agreement and heterozygosity at full and two-field resolution. The two-field comparison drops later fields and expression suffixes.

The conservative review rule writes `candidate.hla.txt` for concordance or an unambiguous gain supported at both resolutions. It retains a whole input profile. Discordant ties, conflicting gains, nonshared calls and resolution differences require manual review. This guard is a project choice. P137 gives no general conflict-resolution procedure.

## Filter exported MuTect evidence

```text
polysolver filter --input evidence.tsv --out review-counts
```

Raw call statistics need `contig position judgement t_ref_count t_alt_count n_ref_count n_alt_count` as tab-separated column names. Raw mode screens counts only. The historical whole-line search requires KEEP, excludes lines containing intron and can disagree with the judgement field. Check warnings. Normal alternate count must be zero and tumour alternate count at least two.

Annotated tables additionally need `individual` and `protein_change`. Exclude multiple passing rows for the same individual and allele. For each remaining change per individual retain the highest tumour alternate count. The first maximum wins a tie. Review **every** competitor in `ambiguous.tsv`. Inspect `decisions.tsv`, `filtered.tsv`, `summary.tsv` and the synonymous and nonsynonymous splits. The split follows supplied labels and the release's three exclusions (`p.A269A`, `p.T214T`, `p.T238T`). Check unparsed labels manually.

**Legacy header warning.** The supplement's annotated example has 55 headers for 56 fields. Its script emits status between judgement and exon_number. The command rejects that file as supplied. For this exact example only, the verifier inserts the missing `status` heading before `exon_number` in a private copy. All values remain unchanged. Verify your exporter before editing any table.

## Compare genotypes with independent calls

```text
polysolver benchmark --input genotypes.tsv --out benchmark
```

Supply a tab-separated header with `sample`, optional `person`, then `truth_a1 truth_a2 truth_b1 truth_b2 truth_c1 truth_c2` and the same six fields with prefix `call_`. Each entry is a complete two-field label such as `A*01:01`. Use one row per sample. Inspect `samples.tsv`, `loci.tsv` and `summary.tsv`. Distinct alleles per sample determine sensitivity and precision. Accuracy counts matching copies including multiplicity. Mean sample rates weight each sample equally, while pooled rates use total counts.

In [Shukla et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4747795/), Supplementary Tables 3 and 4 cover 253 samples from 183 people. The verifier reads paired reference and difference rows, checks the repeated references across six blocks and compares all 759 sample rates. It recovers 1,391 correct, 17 incorrect and 44 missed distinct sample alleles, 1,474 of 1,518 matching copies (A 479, B 495, C 500) and 83 of 83 homozygous calls. Perfect precision is 237/253 or **93.7%** rounded to one decimal. The article reports **93.6%**. These are checks of existing genotypes, separate from typing performance on new data.

## Reproduce the checks

Use Python 3.11 or later, Java 17 or later, Perl with List::Util and POSIX sort, grep, head and cut. The Windows comparison used Git for Windows Perl. Obtain permitted private copies of the [software ZIP](https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.3344/MediaObjects/41587_2015_BFnbt3344_MOESM7_ESM.zip) and [workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fnbt.3344/MediaObjects/41587_2015_BFnbt3344_MOESM6_ESM.xlsx). If unavailable, skip the comparison.

```text
python -B docs/literature/polysolver/verify.py --jar build/cli/omicsmatic-0.4.1.jar --archive publisher.zip --workbook study.xlsx --perl perl --out NEW.json
```

The [verifier](polysolver/verify.py) checks both hashes and uses temporary files. The [component comparison](polysolver/compare_release.py) extracts seven numerical functions, omits unused dependencies, supplies artificial SAM rows at the samtools output boundary and uses List::Util for unique entries. It compares 80 scores and 30 winner positions over five settings, checks profile controls, the original raw call and the annotated filter and split tables. The [workbook comparison](polysolver/validation_table.py) verifies the published counts independently. No original software, participant tables or licensed tools are included.
