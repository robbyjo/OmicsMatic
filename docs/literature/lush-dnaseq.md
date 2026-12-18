# LUSH and wheat variant filtering

**Review before using results.** `call` and `genotype` each process one sample. The study's separate GTX joint genotyping step is **skipped**. Do not use a single-sample file as a joint cohort. The Java filter can operate independently on a cohort VCF.

| Outcome | What to do |
| --- | --- |
| **SKIP3** (exit 3) | Supply the named input or install the pinned release where permitted. If licensing, permissions or the Linux platform prevent this, skip the affected operation. |
| **FAIL2** (exit 2) | Correct the input, dependency, wrong release, option or timeout. Check standard error and any `runtime.log`. Keep existing outputs and retry with a new directory. |
| **NO_RESULT** (exit 0) | No retained rows. Inspect `summary.tsv` and, for filtering, `decisions.tsv`. Do not infer biological absence. |
| **GENOTYPES** | The upstream genotyper writes this placeholder in its sample column. Check `sample.tsv` for the original input name before downstream use. The adapter preserves both strings. |

Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` in each completed transaction. Invalid syntax and destination collisions may only report to standard error. Keep sample-level outputs private.

## Cohort VCF review in Java

Use a Java 17+ OmicsMatic JAR and fresh output directories. Plain and gzipped VCFv4.x inputs need distinct sample names and GT first in FORMAT.

```sh
java -jar "$JAR" lush-dnaseq filter --vcf cohort.vcf.gz --out paper
java -jar "$JAR" lush-dnaseq filter --vcf cohort.vcf.gz --rules authors --out script
```

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/) describes SNPs and indels in 736 tetraploid wheat accessions. The [analysis script](https://github.com/Lucio-Yang/Pan-genome/blob/18a837162977d7a331a702c5990df1bd8f29edee/07.Population_quantative_genetic_analysis/01.SNP%26InDel_genotyping/Readme.md) mentions 621 new and 121 published accessions and refers to a 742-sample file. The released v1.1 VCFs have 736 columns of sample data. No reassignment or exclusion of samples is inferred from that discrepancy.

Both modes reject prior filter failures, nonvariants, multiallelic sites, symbolic or ambiguous alleles and complex changes. A simple indel must differ by fewer than 50 bases after trimming shared context. The tests below use INFO values. Equality at a boundary passes.

| Reject if | SNP | Simple indel |
| --- | --- | --- |
| QD | < 2 | < 2 |
| SOR | > 3 | > 10 |
| FS | > 60 | > 200 |
| MQ | < 40 | unused |
| MQRankSum | < −12.5 | < −12.5 |
| ReadPosRankSum | < −8 | < −8 |

* `--rules paper` is the default. More than 20% of samples with missing or partially missing GT fails the site.
* `--rules authors` follows the script's VCFtools step. It requires at least 80% called chromosomes and minor allele frequency at least 5% among observed alleles. As in [VCFtools 0.1.16](https://github.com/vcftools/vcftools/blob/v0.1.16/src/cpp/entry_filters.cpp#L747-L772), a partial diploid contributes the observed allele. A lone dot contributes one missing allele. Use diploid GT calls or a lone missing dot in this mode.
* `--missing unresolved` keeps absent quality measurements visible. A definite failure takes precedence, otherwise missing required values yield UNRESOLVED. Only KEEP rows enter `retained.vcf`. The audit lists every row in input order.
* `--missing ignore` explicitly tests only observed values and labels every omission with `IGNORED_`. **A retained row under this option does not confirm that absent measurements pass.** Use the original annotated VCF to evaluate all cutoffs.

## Single-sample execution

[Bgi-LUSH, pinned release](https://github.com/Bgi-LUSH/LUSH-DNASeq-pipeline/tree/d282df8b0d6207a1e268cf115216520fe9ab0c87) provides the original programs. Review [its CC BY-NC-SA 4.0 license](https://github.com/Bgi-LUSH/LUSH-DNASeq-pipeline/blob/d282df8b0d6207a1e268cf115216520fe9ab0c87/license) before use. The binaries are separate from OmicsMatic. Use a private Linux x86-64 directory and run the installer only if permitted. Python 3.11+ is needed for the preparation and verification scripts.

```sh
python3 docs/literature/lush/prepare.py --noncommercial --controls --out runtime
B=runtime/example_data/NA12878.sort.dup.bam
R=runtime/example_data/ref/chrM.fa
java -jar "$JAR" lush-dnaseq call --runtime runtime --bam "$B" --bam-index "$B.bai" \
  --reference "$R" --fai "$R.fai" --out single
java -jar "$JAR" lush-dnaseq genotype --runtime runtime --gvcf single/calls.g.vcf.gz --out variants
```

Omit `--controls` for the minimal distribution or use `--source DIR` with a local unmodified checkout. The installer checks all selected files against [source hashes](lush/sources.json). The Java adapter checks the executable, library directory, version file and license before and after each execution. Keep each tool directory free of other files. Supply a coordinate-sorted single-sample BAM with read groups, matching BAI or CSI, FASTA and FAI. The included example uses BAI.

* `call` runs HaplotypeCaller 2.2.0 with the script's GVCF output, PCR model NONE and base quality threshold 20. The default is one thread. The script requests 50. Set `--threads` explicitly for another allocation.
* `genotype` uses GenotypeGVCFs 1.1.0 at the upstream example's confidence 10. It accepts one complete diploid BGZF LUSH gVCF with contigs, reference blocks and genotype likelihoods. The output is `genotypes.vcf.gz`. This is an additional single-sample control. The paper workflow calls GTX for the cohort.
* Each command allows `--timeout` in seconds (default 86400). No automatic installation, mapping, duplicate removal, phasing or imputation is performed.

## Reproduce the checks

Use curl, VCFtools 0.1.16, the installation with controls and a JAR as above.

```sh
python3 docs/literature/lush/interval.py --out intervals
python3 docs/literature/lush/verify.py --runtime runtime --intervals intervals --jar "$JAR" --out comparison.json
```

The extractor downloads only pinned prefixes from the authors' HTTP release and verifies both raw prefix and uncompressed interval hashes. It checks the first excluded site, row counts and order of all 736 samples. The two intervals cover chromosome 1A positions 1–10,000,000.

| Released variants | Input | VCFtools call-rate and frequency pass | Length exclusions among those | Java authors mode with missing metrics ignored |
| --- | ---: | ---: | ---: | ---: |
| SNP | 30,564 | 30,374 | 0 | 30,374 |
| Indel | 2,985 | 2,973 | 33 | 2,940 |

The verifier checks every site against an independent allele count, compares VCFtools site identities and checks every retained line. The released phased genotypes lack the original quality measurements. With default rules 30,564 SNPs and 2,952 indels are unresolved and 33 long indels fail. These files cannot reproduce the original raw-call filtering.

The separate NA12878 example checks all 142 gVCF records and 17 genotyped variants against direct execution. It also checks the upstream example gVCF independently and tests variant thresholds on actual caller annotations. Nine calls pass, one fails and seven are unresolved. These controls establish adapter behavior on the supplied example. Wheat whole-genome calling, GTX joint calls and full study replication remain unverified.
