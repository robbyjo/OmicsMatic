# Compare paired Mutect2 and Strelka2 calls

[Calculate MATH scores](math-score.md) from selected human tumour allele fractions or group supplied scores. Check the conflicting P042 group sizes before interpretation.

[Analyze copy-number timing and focal amplification](cna-timing.md) from existing P042 tables or Sequenza calls. Review differences between the script and Methods before interpreting results. CancerVision execution remains skipped.

Use this Java command to review two **completed** tumour/normal VCFs for the same pair on the same assembly. It compares alleles and applies the five [P042 study criteria](catalog-20261220/README.md#review-p042-somatic-evidence-per-caller) independently to each caller. For an existing table with your own measurements, continue using `p042-somatic-qc --input`.

**CancerVision execution remains skipped.** [Kim and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) report Mutect2 from GATK 4.0 and Strelka2 2.9.10. They do not specify a caller reconciliation rule, the mapping quality statistic or the panel frequency estimator. This audit preserves both calls and issues no consensus or clinical interpretation. Confirm the reported **tumour VAF ≤ 5%** upper bound before drawing conclusions.

## Compare one matched pair

```sh
java -Xmx3g -jar omicsmatic-0.4.1.jar p042-somatic-qc compare --pair A01 --assembly GRCh38 --mutect2 mutect.vcf.gz --strelka somatic.snvs.vcf.gz --strelka-indels somatic.indels.vcf.gz --out new-comparison --no-config --no-log
```

* Omit `--strelka-indels` when `--strelka` contains both kinds or only one kind. Provide plain UTF-8 VCF or gzip/BGZF. Keep a separate, private output directory for each run.
* Check pair identity and genome build from the original provenance. The two labels you supply cannot establish either fact. Each VCF must contain exactly two named samples. The defaults are TUMOR and NORMAL. Override them with `--mutect-tumor`, `--mutect-normal`, `--strelka-tumor` and `--strelka-normal` as needed. Column order can differ.
* Records must be ordered by position within one block per chromosome. In a combined Strelka file this applies independently to SNVs and indels. The TIR field identifies indels there. Within one caller repeated literal alleles are an error. Supply uppercase explicit alleles using A, C, G, T or N. Symbolic and reference-only records are unsupported.
* Keys are exactly CHROM, one-based POS, REF and ALT. The command does no liftover, normalization, contig alias conversion or haplotype matching. Equivalent events with different representations can appear as single-caller observations. Memory use scales with the Mutect2 allele index and any supplemental measurements. Strelka records stream through the index.

## Measurement choices

Mutect2 contributes each ALT's tumour and normal FORMAT AD counts and the reported tumour FORMAT AF. Multiallelic records split in ALT order. For [Strelka](https://github.com/Illumina/strelka/blob/v2.9.10/docs/userGuide/README.md), use the first tier of the ALT base's AU, CU, GU or TU vector for a single substitution, and the first TIR tier for a length-changing indel. Strelka records must be biallelic. These count conventions are explicit choices for this audit. The original study does not specify them.

**Supply missing measurements only when documented.** No allele fraction is inferred from counts. INFO MQ, VCF QUAL and panel membership are never substituted for the reported measurements. With `--metrics measurements.tsv` use the following tab-separated header and an optional subset of caller-specific allele keys. These rows illustrate the format only.

```tsv
pair	chrom	pos	ref	alt	caller	mq	tumor_vaf	panel_af
A01	chr1	100	A	C	Mutect2	30	-	0.001
A01	chr1	100	A	C	Strelka2	28	0.04	0.001
```

Use fractions, with a dash for missing values. The AF column may fill an absent value or confirm the exact decimal already reported. A conflicting value, duplicate key, different pair or unmatched row fails the comparison. No measurement transfers between callers. A known failed criterion takes precedence over missing evidence. PASS requires all five inclusive criteria to pass.

## Results and corrective actions

Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`. **SKIP3** means restore a missing or unreadable input. **FAIL2** means check the sample roles, caller assignments, allele representations, ordering, field counts and measurements before retrying in a fresh directory. A failed comparison publishes no result tables. **NO_RESULT** signals zero paired alleles. Verify identifiers, build and representation before interpreting any single-caller rows.

| Output | How to read it |
| --- | --- |
| `decisions.tsv` | Every ALT with its original FILTER, evidence, individual checks and overall decision. A dash in a metric means missing. |
| `comparison.tsv` | One row per distinct key. BOTH means present in both files, even for filtered calls. A dash in the other caller's columns means absent. A dot is a literal VCF FILTER value. |
| `summary.tsv` | Per-caller allele counts. `filter_pass` counts the original literal PASS flag. `pass`, `fail` and `unassessable` describe only the P042 checks. |
| `concordance.tsv` | Counts for each observed pair of decisions. A dash indicates file absence, while UNASSESSABLE indicates an observed allele with insufficient evidence. |

## Independent public benchmark

The [SEQC2 HCC1395 reference study](https://www.nature.com/articles/s41587-021-00993-6) provides paired cancer-cell-line data. Use the original BWA WGS_EA_1 [MuTect2](https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SNVs/vcfs/WGS/WGS_EA_1.bwa.muTect2.vcf.gz) and [Strelka](https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SNVs/vcfs/WGS/WGS_EA_1.bwa.strelka.vcf.gz) files. The former declares 3.8-0-ge9d806836 and the latter names 2.8.4 in its command path with source version UNKNOWN. Neither is the P042 release. These are software comparison inputs, independent of the breast-cancer cohort.

Place both original compressed files in one directory. The [Python 3.11+ checker](caller-comparison/verify.py) pins both file hashes, executes the packaged JAR in a temporary directory, reads the source tables independently and checks every row of all four outputs.

```sh
python -B docs/literature/caller-comparison/verify.py --java java --jar omicsmatic-0.4.1.jar --tables original-vcfs --out comparison.json
```

The comparison checked 2,869,818 caller observations across 2,663,897 distinct literal keys. There were 205,921 shared alleles, 176,104 unique to Mutect2 and 2,281,872 unique to Strelka2. Of the shared alleles, 98,055 had the original FILTER set to PASS in both files.

| Caller | ALT rows | Original FILTER PASS | P042 PASS | P042 FAIL | P042 UNASSESSABLE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mutect2 | 382,025 | 106,828 | 0 | 313,743 | 68,282 |
| Strelka2 | 2,487,793 | 145,476 | 0 | 2,056,217 | 431,576 |

**No row had sufficient evidence to pass all five checks.** Neither file establishes the P042 panel frequency or mapping quality measure. For shared keys, 19,049 failed both assessments and 24,940 were unassessable in both. In 161,438 cases only Mutect2 failed and in 494 only Strelka2 failed. The other assessment in each of those cases was unassessable. These counts describe evidence availability and the reported thresholds. They do not measure cancer detection accuracy.
