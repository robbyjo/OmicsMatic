# Add METAL frequencies to APEX results

`apex-qtl frequencies` adds the pooled effect-allele frequency to each marginal or stepwise result. It runs in Java without installing either upstream program. Keep the original input files and the METAL weighting settings with your output.

**Check the assembly, strand and population first.** Use the same assembly, chromosome names, forward alleles and normalized representation in both files. The build argument declares the assembly of an untagged METAL file. It cannot verify its coordinates. Check ambiguous A/T and C/G sites against a trusted reference. No strand inference, liftover, rsID matching or indel normalization is performed.

## Try the command

Save each block as a UTF-8 tab-separated file using its indicated name. These small illustrative inputs deliberately use different orientations and weights.

`a.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
1:100:A:C	A	C	0.2	-	100	0.2	0.2	+
```

`b.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
1:100:A:C	C	A	0.1	-	100	0.1	0.6	+
```

`marginal.tsv`

```tsv
gene	build	variant	beta	se	pvalue
G	GRCh38	1:100:A:C	0.30	0.1	0.0027
H	GRCh38	1:100:C:A	-0.40	0.2	0.0455
```

```text
java -jar omicsmatic.jar metal-native --scheme stderr --inputs a.tsv b.tsv --out pooled
java -jar omicsmatic.jar apex-qtl frequencies --results marginal.tsv --metal pooled/primary.tsv --build GRCh38 --scope variant --out shared
```

The inverse-variance weights are 25 and 100. After allele alignment the A frequency is (25 × 0.2 + 100 × 0.4) / 125 = 0.36. Expect 0.64 for G and 0.36 for H in `shared/annotated.tsv`. The two input betas and their signs stay unchanged. Check the [METAL weighting and participant overlap rules](../metal-native.md) before pooling your own cohorts.

If different genes use different contributing samples, supply gene-specific markers. For a separate example, save this as `by-gene.tsv`.

```tsv
MarkerName	Allele1	Allele2	Freq1
G|1:100:A:C	C	A	0.55
H|1:100:A:C	C	A	0.70
```

```text
java -jar omicsmatic.jar apex-qtl frequencies --results marginal.tsv --metal by-gene.tsv --build GRCh38 --scope gene --out specific
```

Expect 0.55 and 0.30 in `specific/annotated.tsv`. Reuse a marker across genes with `--scope variant` only when one pooled frequency applies to all of them.

## Files and checks

- **Results** can be [native APEX](NATIVE.md) `marginal.tsv` or `signals.tsv`. Other tabular results need unique `gene`, `build` and `variant` columns. Represent effect allele dosage as ALT in `CHROM:POS:REF:ALT`, using uppercase A/C/G/T strings and a canonical positive integer position. For published EA/NEA data, put NEA first and EA last. This declares analysis orientation without establishing the genomic reference. Gene and chromosome names must match exactly. Allele order may differ. Gene IDs cannot contain whitespace or a vertical bar.
- **METAL** can be [native](../metal-native.md) `primary.tsv` or a tab-separated export with `MarkerName`, `Allele1`, `Allele2` and `Freq1`. An optional `build` column must agree on every row. Supply marker IDs as in the examples. Check that Allele1 and Allele2 describe the same allele pair as the ID. Freq1 is the frequency of Allele1 and must be a finite decimal from zero through one. The join accepts explicit indels even though native METAL pooling takes single bases. Either file may be gzipped.
- **Output** preserves the ordered result fields and adds `metal_eaf` and `metal_alignment`. DIRECT uses Freq1 when Allele1 is ALT. SWAPPED uses its decimal complement. An allele pair at the same position with a different alternate allele has a different key. METAL betas, directions, standard errors and P values are never substituted for APEX fields. Input SHA-256 values and match counts are recorded in the manifest. Memory usage scales with the two key sets.

**Review warnings before filtering.** Missing matches remain in order as NA and MISSING. Review the extra `unused.tsv` rows for non-leads or incompatible keys. A partial join emits warnings on the console and in `WARNINGS.md`. **SKIP3** means a required file is absent or the two key sets have no matches. Restore the files or reconcile the keys. **FAIL2** includes duplicate gene–variant rows, repeated METAL keys even after swaps, malformed frequencies or build conflicts. Correct the reported input and retry in a fresh directory. Neither failure mode publishes partial tables.

## P212 evidence

The [AJHG study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) used METAL in parallel to supply frequencies absent from APEX. We reconstructed the join from released pooled frequencies. The original METAL command, marker weights and cohort input files remain unavailable. The authors’ joint, marginal and isolated estimates have distinct meanings. See the [earlier comparisons](PAPERS.md) and [frequency checks](FREQUENCIES.json).

| Check | Results | Comparison |
| --- | ---: | --- |
| Joint S2 rows, gene-specific keys | 18,818 | All EAFs matched the isolated archive. All 12 missing joint P values were retained. |
| Marginal results, 18,100 shared keys | 18,818 | All EAFs matched S2. Orienting each input frequency to the lexically last allele exercised 9,242 direct and 9,576 swapped matches. |
| SH3RF2, Table S4 | 3 leads | Two direct and one swapped. Largest absolute difference from S2 was 0.0004. The FUSION-only lead rs72818497 was correctly listed as unused. |

For rs2097969, S4 uses expression-increasing T and reports 0.381. S2 uses C and reports 0.6192. The command returns 0.619 from the rounded S4 value and preserves the S2 beta of −0.137251. Prefer the [publisher workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0002929725003593-mmc2.xlsx) for checking precision. The [released S2 text](https://zenodo.org/records/16647432) rounds frequencies to two places, differing by up to 0.005.

**Weighting remains unresolved.** Each of the four pooled frequencies in S4 differs from the equal-cohort mean by at most 0.001. None is within 0.001 of the mean weighted by the Table 1 counts of 296 and 706. This tolerance allows up to 0.0005 rounding in both the weighted inputs and pooled display. These comparisons cannot identify METAL weights or marker-specific sample counts.

### Repeat the study checks

Restore [the verified study bundle](STUDY-REFERENCES.json) and extract it under `restored`. Use the [source extraction procedure](../../../tools/literature/apex/study_extract.py) and original deposits if rebuilding the selected files. From the repository root, run with Python 3.11 or newer and Java on PATH.

```text
python -B tools/literature/apex/study_frequencies.py --jar omicsmatic.jar --sources restored/sources --selected restored/selected --out study-check
```

The [checker](../../../tools/literature/apex/study_frequencies.py) verifies source hashes, reformats released pooled frequencies as METAL input to the join, and compares every output field in order. It also writes `checked.json` and the three sets of tables. It performs no association fitting or new cohort pooling.
