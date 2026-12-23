# GWAS coordinates, alleles and annotations

For the R047 PLINK arrays use [gwas-liftover array-vcf](array-liftover.md). This native Java command follows CrossMap 0.2.7 for VCF records. It retains ALT and genotype codes even on the reverse strand.

Check the source assembly, target assembly, chain direction, contig names and effect allele before combining association results. A coordinate match alone does not establish allele agreement.

## Paper scope

* [R042 methods, colocalization](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) describe lifting Pan-UKBB positions from GRCh37 to GRCh38 with pyliftover 0.4.1 and using pyfaidx to check alleles, including positions already on the target build. The Java commands implement point projection and explicit biallelic SNV correction. They do not infer the study's allele coding, run colocalization or reconstruct the authors' cohorts.
* [R040 supplement, pages 33 and 38](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=33) describes BCFtools/liftover for All of Us positions and transanno for gene and variant projection to JG2.1.0. Supply the appropriate assembly-specific files separately. The examples use tested software versions and settings. The supplement does not specify every version or option.

## Java point and allele checks

Use a tab-separated header with `id`, `chrom`, `pos` and optionally `strand` (defaults to `+`). Use literal contig names. Input and output default to one-based positions. Pass `--base 0` for zero-based coordinates in both directions. Use an uncompressed target FASTA with a matching adjacent `.fai`.

```sh
java -jar omicsmatic.jar gwas-liftover points --input points.tsv --chain hg19ToHg38.over.chain.gz --out positions
java -jar omicsmatic.jar gwas-liftover alleles --input snvs.tsv --chain hg19ToHg38.over.chain.gz --target hg38.fa --out corrected
java -jar omicsmatic.jar gwas-liftover alleles --input already38.tsv --target hg38.fa --out checked
```

* Inspect `status.tsv` by input row. `mappings.tsv` retains all candidates in descending chain score, including multiple hits. Unknown contigs and gaps have separate statuses. A top score does not resolve an ambiguous projection.
* For `alleles`, add `ref` and `alt` on the stated strand. Optional `beta` and `eaf` must refer to ALT. Supply finite values and frequencies in [0, 1]. Omit the chain only for coordinates already on the target. The command complements reverse hits before comparison. If the target reference matches ALT it swaps alleles, negates beta and replaces eaf with 1 − eaf.
* Use `alleles.tsv` only after checking exclusions. It contains uniquely positioned, reference-matched, distinct A/C/G/T pairs. Other variants, unresolved positions and reference mismatches stay in the status report. The command does not infer unknown strands or harmonize indels. Keep row numbers when identifiers repeat.

## External providers

Install [BCFtools and the liftover plugin](https://github.com/freeseek/score) 1.22 with patch date 2024-09-27 and [transanno](https://github.com/informationsea/transanno) 0.4.5 in a private Linux environment. For example, use Bioconda packages `bcftools=1.22`, `bcftools-liftover-plugin=1.22` and `transanno=0.4.5`. Set `BCFTOOLS_PLUGINS` to the directory containing liftover.so. Provide indexed FASTAs and text VCF with declared contigs and tags. For annotations include top-level gene features and their children. Use a new output directory for each run and set `--timeout` in seconds if the default 3600 is insufficient.

```sh
java -jar omicsmatic.jar gwas-liftover bcftools --bcftools /path/bin/bcftools --input stats.vcf --chain aToB.chain --source a.fa --target b.fa --out bcf
java -jar omicsmatic.jar gwas-liftover transanno-vcf --transanno /path/bin/transanno --input stats.vcf --chain aToB.chain --source a.fa --target b.fa --out variants
java -jar omicsmatic.jar gwas-liftover transanno-genes --transanno /path/bin/transanno --format gtf --input genes.gtf --chain aToB.chain --out genes
```

Use `--format gff3` for GFF3. Check `summary.tsv`, both mapped and rejected files and `provider.log`. Gene totals can conceal partial transcript mappings. Output can be unsorted. Review SRC, SWAP, FLIP, REF_CHANGED and all effect fields before reuse. The fixture's ALT swap converts ES and AF from 0.25 and 0.1 to −0.25 and 0.9 under BCFtools. transanno clears both values. Missing statistics must stay missing.

**SKIP3** means a required file, index or supported provider is unavailable. Restore it, check the plugin search path and rerun in a fresh directory. **FAIL2** means settings, records, execution or validation failed. Correct the reported problem before retrying. Check `analysis-status.json` for runs that created an output directory. Even a successful run can have rejected rows.

## Reproduce the checks

Use Python 3.11 or newer with assertions enabled. For the Java comparison install [pyliftover](https://github.com/konstantint/pyliftover) 0.4.1 and [pyfaidx](https://github.com/mdshw5/pyfaidx) 0.8.1.3. Use the [UCSC hg19 to hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) with SHA-256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`. Each command requires a fresh work path and receipt path.

```sh
python gwas-liftover/verify.py --java /path/bin/java --jar omicsmatic.jar --chain hg19ToHg38.over.chain.gz --work point-check --receipt points.json
python gwas-liftover/verify-providers.py --java /path/bin/java --jar omicsmatic.jar --bcftools /path/bin/bcftools --transanno /path/bin/transanno --work provider-check --receipt providers.json
```

The first comparison checks all reported coordinates, scores, strands and hit counts on sampled human positions and controlled chains, plus synthetic FASTA lookups. The second compares mapped and rejected records against direct provider runs on synthetic VCF, GTF and GFF3 inputs. Both include missing dependencies and invalid options. Neither comparison validates a complete cohort or a specific JG2.1.0 reference.
