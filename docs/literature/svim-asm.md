# P109 grapevine structural variant comparison

Run `svim-asm` with Java 17 or later. Two steps use the original programs on Linux. Graph filtering and verification of existing summary metrics run in Java. These operations are for prepared study inputs.

**Check versions and call set direction before analysis.** [P109 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631756/#Par33) reports SVIM-asm 1.0.3. [Supplementary Method 5, PDF pp. 24–25](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631756.1/41588_2024_1967_MOESM1_ESM.pdf#page=24) reports 1.0.2 and supplies the commands. Specify a release explicitly. Both profiles apply the supplementary options. Neither resolves which executable generated the authors' results. The comparison direction was unspecified and affects the reported performance.

## Prepare the two external programs

Use Linux with Python 3.12, pip 22.3 or newer, an executable scratch filesystem with symlinks and BCFtools on PATH or via `--bcftools FILE`. Truvari dependencies may need GCC, G++, make, Python development headers, zlib and libffi. Install only where permitted and select a new directory per tool. Do not relocate these environments.

```sh
python3.12 docs/literature/svim-asm/prepare.py --tool svim-asm-1.0.3 --download --out asm103
python3.12 docs/literature/svim-asm/prepare.py --tool svim-asm-1.0.2 --download --out asm102
python3.12 docs/literature/svim-asm/prepare.py --tool truvari-4.1.0 --download --out comparison
```

The [helper](svim-asm/prepare.py) checks primary package hashes and installed versions, then records filenames, resolved dependencies and module checksums. See the original terms for [SVIM-asm 1.0.3](https://pypi.org/project/svim-asm/1.0.3/) and [1.0.2](https://pypi.org/project/svim-asm/1.0.2/) (GPLv3) and [Truvari 4.1.0](https://pypi.org/project/Truvari/4.1.0/) (MIT). Use trusted local environments. Replace `--download` with `--wheelhouse DIR` for offline setup with the exact selected release archive, pip, setuptools, wheel, dependencies listed in the helper and their build and runtime dependencies. External steps check the saved receipt and use a per-process timeout of 86,400 seconds unless overridden by `--timeout SECONDS`.

**If installation is unavailable or disallowed, skip the affected step.** Exit 3 (SKIP3) indicates unavailable software or inputs. Restore the named prerequisites when permitted. Exit 2 (FAIL2) indicates invalid options or input, inconsistent evidence, a failed process or a failed check. Review the message and the step logs before retrying in a new directory. Check standard error when no output directory could be created. No external program is installed by the Java command.

## 1. Call variants from assembly alignments

Supply an uncompressed indexed FASTA and existing sorted, indexed BAMs, one per assembled haplotype. P109 aligned assemblies against PNT2T with minimap2 2.21, preset asm5 and SAM, eqx and cs options, followed by SAMtools sorting and indexing. Verify the exact reference sequences and assembly origin independently. Matching names and lengths do not prove identity. The [authors' MC command](https://github.com/zhouyflab/Grapepan/blob/c6d68c14cf5181d8b3f36161eba63e4793b906e9/pangenome/MC) names PN. Keep assembly BAMs distinct from raw long reads used by SVIM.

```sh
java -jar omicsmatic-0.4.1.jar svim-asm call --mode haploid --release 1.0.3 --runtime asm103 \
  --reference PN.fa --sample accessionA --bam hap1.bam --out haploid --no-config
java -jar omicsmatic-0.4.1.jar svim-asm call --mode diploid --release 1.0.2 --runtime asm102 \
  --reference PN.fa --sample accessionA --bam hap1.bam --bam2 hap2.bam --out diploid --no-config
```

Use `--fai`, `--bam-index` and `--bam2-index` to override sidecars (.fai and .bam.bai or .bam.csi). Use a simple alphanumeric sample ID with optional underscores, periods and hyphens. Both modes support both releases. The settings are `--query_names --interspersed_duplications_as_insertions --min_sv_size 50`. Other caller settings remain at release defaults. Keep `raw.vcf`, the BCFtools sorted `variants.vcf.gz` and tabix index, `sv-lengths.png` and `records.tsv` private. The table preserves the caller's field values and counts both sides of breakends separately. A haploid call can have GT 1/1. In diploid calls the order of BAMs matters. No raw-read depth or QUAL threshold is applied.

## 2. Filter graph calls separately in Java

```sh
java -jar omicsmatic-0.4.1.jar svim-asm filter --stage both --vcf graph.vcf.gz --out graph-filter --no-config
```

Use a plain or gzipped graph-deconstruction VCF with declared LV and PS tags, valid site IDs and LV values. This is the [vcfbub 0.1.0](https://github.com/pangenome/vcfbub/blob/26a1f0cb216a423f8547c4ad0e0ce38cb9d324b9/src/main.rs#L159-L201) operation on graph variants. Do not use the assembly caller VCF here.

- `reference` runs the level-zero filter with a 10,000,000-base reference limit.
- `alleles` runs the level-zero filter with a 100,000-base maximum literal allele length.
- `both` applies the stages in that order. Equality passes the length check. A child of a site removed for excessive length can survive without any change to LV or PS. The next stage re-evaluates it. A single combined threshold can yield different output.

Review `filtered.vcf`. Malformed records are rejected, including a lone missing sample field that the original writer can drop. Retained topology and genotypes still require interpretation. The article subsequently describes vcfwave realignment, splitting and per-individual extraction. Those steps are not performed here. The [PanGenie population workflow](https://github.com/zhouyflab/Grapepan/blob/c6d68c14cf5181d8b3f36161eba63e4793b906e9/population/sv-calling.sh) remains pending.

## 3. Compare one individual at a time

```sh
java -jar omicsmatic-0.4.1.jar svim-asm bench --runtime comparison --base diploid/variants.vcf.gz \
  --comp graph-accessionA.vcf.gz --regions confident.bed --out compared --no-config
java -jar omicsmatic-0.4.1.jar svim-asm metrics --summary compared/benchmark/summary.json --out checked --no-config
```

The example treats assembly calls as baseline and graph calls as the comparison. Choose these roles explicitly. Provide biallelic single-sample VCFs with GT first, matching sample IDs, declared contig lengths and the same coordinate system. Supply sorted nonoverlapping zero-based half-open confident intervals in a plain BED. **Check interval edges.** OmicsMatic passes the BED through unchanged. Truvari 4.1.0 internally adds one to the interval end and merges overlapping intervals, which can join adjacent intervals. Review boundary calls before interpreting the scores. The supplement mentions Dipcall. The adapter uses those supplied intervals via `--includebed` and sorts and indexes both inputs in scratch. It does not infer confident regions or apply the unspecified GIAB and length stratification.

**Compatibility warning.** The published `--multimatch` argument is rejected by the specified Truvari release. The adapter interprets this as `--pick multi`, with `-r 1000 -C 1000 -O 0.0 -p 0.0 -P 0.3 -s 50 -S 15 --sizemax 100000`. This is an explicit interpretation of the published command. Inspect the original `benchmark/` outputs including parameters, summary JSON and classified VCFs. Temporary input paths in the upstream logs expire after completion.

`metrics.tsv` checks unweighted precision using TP-comp and FP, recall using TP-base and FN, and the corresponding F1. Multiple matches can give different TP counts. An empty denominator makes all three undefined. When both sets are nonempty but no calls match, precision and recall are zero and F1 is undefined. Undefined values are NA. The independent `metrics` command needs only an original summary and Java.

**Read WARNINGS.md and analysis-status.json.** A successful run with no output records or undefined F1 has status NO_RESULT. Check thresholds, region selection, both call sets and the original evidence before interpreting it. A zero or missing score is not proof of biological absence.

## Comparison tests

See [verify.py](svim-asm/verify.py) for direct release comparisons on synthetic inputs. These checks use BCFtools 1.19, SAMtools, independent caller installations and the upstream vcfbub executable. They validate the named operations without claiming replication of the authors' cohort or performance.
