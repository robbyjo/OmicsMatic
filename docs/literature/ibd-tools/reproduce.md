# Reproduce the IBD controls

Restore the named references by their exact GCS generations. Check SHA-256 and file length after download. Place `hap.vcf.gz`, `ends.vcf.gz`, `ceu.vcf.gz`, `ceu-array.vcf.gz`, `hap.map`, `ends.map` and `ceu.map` together under `fixtures/`. The first two pairs are the two programs’ public test inputs. The two CEU VCFs use the same GRCh37 chromosome 22 genetic map. The reference manifest also identifies the release panel, map archive, HapMap SNP sites and supplementary PDFs used for the settings audit. [Reference manifest](REFERENCE-GCS.json)

```sh
python tools/literature/install_ibd_tools.py --home /path/to/browning-ibd
./gradlew test --tests org.jlinalg.cli.IbdWorkflowCliTest executableJar
python tools/literature/ibd_compare.py fixtures /path/to/new-comparison \
  build/cli/omicsmatic-0.4.1.jar /path/to/browning-ibd
```

Use `--java` to specify the JDK executable if needed. The comparator launches independent upstream commands, specifying each paper’s parameters separately from the packaged profiles. It compares all rows as multisets since concurrent writers can emit rows in different orders. Error-rate recommendations, inclusion of a length exactly equal to 3 cM, missing or mismatched JARs, excluded samples, no calls and known sharing on specific haplotypes have separate controls. The packaged output and reference runs contain sample-level data and are reproducible from these instructions.

The sequence window contains biallelic SNPs from 22:20,000,000–24,000,000 in 99 CEU samples of the Phase 3 release. The array-marker panel contains those same samples across chromosome 22 at biallelic SNPs present with the same position and alleles in the GRCh37 HapMap3 SNP release. Sample selection uses `pop == CEU` in `panel.tsv`. The phased genotypes come from 1000 Genomes in both cases. The HapMap3 positions reproduce an independent array-marker control. Original UK Biobank or TOPMed cohorts, private SCA4 pedigrees and the ancient-DNA imputation benchmark are outside this empirical comparison. [1000 Genomes release](https://www.internationalgenome.org/category/phase-3/) · [Measured results](QUALIFICATION.json)
