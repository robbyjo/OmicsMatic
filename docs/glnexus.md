# Joint genotyping with GLnexus

Use `glnexus joint-call` to combine per-sample gVCFs into a cohort BCF with the original GLnexus 1.4.1 executable. Select the caller preset or a custom YAML configuration explicitly. Cohort membership can change both the set of alleles and the genotypes, so use a separate input manifest and output directory for each cohort. [Upstream guide](https://github.com/dnanexus-rnd/GLnexus/wiki/Getting-Started) · [Tagged configurations](https://github.com/dnanexus-rnd/GLnexus/blob/v1.4.1/src/cli_utils.cc)

## Install the executable

On Linux x86-64, download the official binary into a user-owned directory. These commands verify the exact release used in qualification. [GLnexus 1.4.1 release](https://github.com/dnanexus-rnd/GLnexus/releases/tag/v1.4.1)

```sh
mkdir -p "$HOME/.local/share/omicsmatic/glnexus/1.4.1"
cd "$HOME/.local/share/omicsmatic/glnexus/1.4.1"
curl -fL -o glnexus_cli https://github.com/dnanexus-rnd/GLnexus/releases/download/v1.4.1/glnexus_cli
printf '%s  %s\n' e77e4fdb611a7c88eb23a9df96b6d46468c80d0e7153c6f40a0db4b4cadec24c glnexus_cli | sha256sum --check
chmod u+x glnexus_cli
./glnexus_cli --help
```

Return to the directory containing the OmicsMatic JAR and inputs before running the analysis. Windows users can run the JAR and the original binary together on an available Linux host.

## Run joint calling

List one local gVCF path per line in `family.list`. Resolve relative entries from the list's directory. Supply single-sample gVCFs with distinct sample names and the same reference assembly. For example, create a trio list containing `child.g.vcf.gz`, `mother.g.vcf.gz` and `father.g.vcf.gz` on separate lines.

```sh
java -jar omicsmatic-0.4.1.jar glnexus joint-call \
  --gvcf-list family.list --caller-config DeepVariant_unfiltered \
  --glnexus "$HOME/.local/share/omicsmatic/glnexus/1.4.1/glnexus_cli" \
  --threads 2 --out family-joint
```

Use `--bed intervals.bed` for zero-based, half-open calling intervals and `--mem-gbytes N` for the GLnexus memory setting. Use `--timeout SECONDS` when the expected duration exceeds the command default. To genotype a duo and its corresponding trio, run the command separately with each manifest. Select `DeepVariantWGS` for the corresponding filtered WGS configuration. `DeepVariant_unfiltered` disables the preset's allele-quality and genotype-quality thresholds and genotype revision. The catalog includes a study reporting an AQ1 cutoff of 20 without a complete caller configuration. Match the original configuration before attributing a run to that study. [Paper settings](literature/glnexus/STUDIES.md)

The binary result is `cohort.bcf`. A BCF-capable reader can inspect its samples, variants and per-sample fields.

```sh
bcftools query -l family-joint/cohort.bcf
bcftools view -H family-joint/cohort.bcf
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' family-joint/cohort.bcf
```

The manifest records the sample order, record and genotype counts, BCF checksum and the configuration CRC32C reported by GLnexus. To compare the packaged command against the upstream executable, run this [synthetic joint-call check](literature/glnexus/compare_joint_call.py) on Linux with Python 3, Java, GLnexus 1.4.1, bcftools, bgzip and tabix. For example, run the following from the repository root.

```sh
python3 docs/literature/glnexus/compare_joint_call.py --glnexus "$HOME/.local/share/omicsmatic/glnexus/1.4.1/glnexus_cli" --jar build/cli/omicsmatic-0.4.1.jar
```

## Warnings and required actions

| Status | What to do |
| --- | --- |
| Exit 3, runtime unavailable | Read `WARNINGS.md`. On a supported Linux host, supply the 1.4.1 binary with `--glnexus`. If installation is unavailable, record the analysis as skipped. |
| Exit 2, invalid input or failed analysis | Read the diagnostic, check manifest paths, sample IDs, contigs, BED coordinates and the exact preset or YAML, then rerun in a fresh output directory. |
| Zero output sites | Check that the selected interval contains candidate alleles surviving the configuration. A header-only cohort BCF can be a valid result. |
| Trailing storage in missing allele-depth fields | GLnexus 1.4.1 can leave extra bytes after the end of a missing FORMAT/AD vector. HTSlib reads this value as missing. OmicsMatic preserves the upstream BCF, reports the affected sample-vector count and validates the remaining fields. |
| Allocator warning from GLnexus | The source executable can warn when jemalloc is unavailable. Review runtime and memory use for the intended cohort size. |
