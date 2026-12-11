# Review de novo small-variant calls in a family

The `dragen trio-candidates` command reviews a joint VCF for one child and two named parents. It uses the child's existing DRAGEN small-variant DN and DQ annotations. The two paper profiles reflect published variant filters for cleft palate and PRKCI. Generating the original annotations requires pedigree-aware calling. [DRAGEN 3.7 small-variant documentation](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/DeNovo_SmallVariant_fDG.htm) · [Cleft-palate paper, P208](https://doi.org/10.1016/j.ajhg.2025.09.009) · [PRKCI paper, P222](https://doi.org/10.1016/j.ajhg.2025.08.008)

```sh
java -jar omicsmatic.jar dragen trio-candidates \
  --input family.joint.vcf.gz --child CHILD --mother MOTHER --father FATHER \
  --profile p208 --maf-info MAX_GNOMAD_AF --out new-review
```

The example assumes the input defines an allele-specific external population frequency called `MAX_GNOMAD_AF`. Supply the actual INFO ID and document how the frequencies from gnomAD exomes v2.1.1 and gnomAD v3.1.2 were combined. P208 Table S4 supplies `max_AF`. The PRKCI paper describes a frequency cutoff in the two gnomAD releases. Neither a trio's own INFO/AF nor a blank frequency establishes population rarity. Omitting `--maf-info` still produces the trio QC table. An optional `--absent-info` flag uses an externally documented absence from both gnomAD releases. Its VCF header must declare Number=A and Type=Integer, with 1 meaning confirmed absent. An explicit population frequency uses Number=A and Type=Float.

| Criterion | Default interpretation |
| --- | --- |
| Site | FILTER=PASS and QUAL ≥30 |
| Child | Fully called genotype carrying the reviewed ALT, DN=DeNovo and DQ >2 |
| All three people | GQ ≥20 and DP ≥10 |
| Each parent | Diploid reference GT and FT=PASS |
| Each parent's allele balance | Candidate ALT reads divided by the sum of all AD counts, strictly <0.05 |
| P208 population frequency | Strictly <0.001 |
| P222 population frequency | Strictly <0.005 |

The papers describe a “quality score of 30” without specifying the inequality. The default includes 30 and higher values. Use `--qual-rule equal` for exactly 30 or `--qual-rule greater-than` for a strict lower bound. The publications also leave the encoding of parental filter success and the treatment of other alternate alleles open. The default requires explicit parental FT. Select `--parent-ft site-if-missing` only when input provenance supports using site PASS for an absent sample filter. Use `--parent-ab all-alt` to count every nonreference read in the numerator. The manifest records these choices.

## Reading the results

- `trio-qc.tsv` contains sequence alleles that passed every assessable trio criterion with all required evidence present.
- `candidates.tsv` contains QC-passing alleles with frequency evidence below the selected cutoff or explicit, confirmed population absence. Additional paper steps such as coding-consequence annotation, cohort ascertainment and manual read review are separate.
- `audit.tsv` retains the raw call fields used for each literal ALT, the frequency disposition, and the lists of failed and unassessed checks. A known failure excludes the allele even if other fields are missing. A child carrying two different alternate alleles has a single genotype-level DN and DQ. The individual ALT assignment is unassessed. Symbolic records and breakends are counted separately in the manifest.
- For a missing file, restore the input and rerun in a new output directory. For a malformed VCF or a conflict between a positive frequency and verified absence, correct the input and rerun. The final status and warnings appear in the output directory. Failed analyses publish no partial candidate table.

## Verification

`verify_trio.py` projects the explicitly printed genotype, depth, quality, filter and allele-depth fields from the version 3.7 manual's example. The manual joins its parental columns on one line and prints the position beside the missing ID. The verifier separates those fields and assigns neutral sample IDs. It leaves parental DN/DQ unspecified and does not supply population evidence. The child's DN is DeNovo and its DQ is 0.6737, below both studies' thresholds. The program also compares both profiles on a separate boundary panel. Its rows exercise program behavior and carry no cohort interpretation.

```sh
python verify_trio.py --java /path/to/java --jar /path/to/omicsmatic.jar --work new-comparison
```
