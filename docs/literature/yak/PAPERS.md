# Yak in mouse and human genome assembly

The 250 archived full texts contain two applied Yak studies. Both used parental short-read k-mer databases for Hifiasm. The mouse study also used Yak to measure haplotype switch and Hamming errors. Tested commands are `yak count`, `yak count-original`, `yak trioeval` and `yak trioeval-original`. [Full-text audit](SOURCE-ROLES.json) · [Numerical comparisons](STUDY-COMPARISON.json) · [Command guide](WORKFLOW.md)

## P164 — mouse parental k-mers and haplotype error

The authors crossed CAST/EiJ dams with C57BL/6J sires. They separately prepared Illumina k-mer databases with Yak v0.1-r66-dirty for Hifiasm and Merqury v1.3 for Verkko. They evaluated the base assemblies with `yak trioeval`. Supplementary Table 1 lists seven configurations per strain and 28 numeric rate cells. Its bold boxes select Verkko v1.2 for C57BL/6J and v1.3.1 for CAST/EiJ. The r66 source commit prints the literal suffix `-dirty`. [Article and data availability](https://doi.org/10.1038/s41588-025-02367-z) · [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597820.1/41588_2025_2367_MOESM3_ESM.xlsx) · [Yak r66 source](https://github.com/lh3/yak/tree/4bdd51dd6e5a765e8eb46721c3cef2a318c170bc)

We independently tested complete chromosome 19, the smallest mouse autosome. The paper's two RagTag anchors supplied the markers from chromosome records CM001012.3 and OW971835.1. We evaluated the final, curated chromosome records OZ077260.1 and OZ077279.1. The input represents one sequence copy per reference. We used 31-mers without a Bloom filter and one-copy minimum and middle thresholds. The direct original, packaged original and native Java routes agreed on all 107,627,659 stored hash/count entries across the two databases and every byte of both trio reports, including 3,174 fragment records. More than 99.6% of classified markers supported the expected strain in each final chromosome. [Mouse project](https://www.ebi.ac.uk/ena/browser/view/PRJEB47108) · [Chromosome results and published rate cells](STUDY-COMPARISON.json)

**Historical whole-genome rate comparison remains pending.** The 28 published rates evaluate base assemblies against parental Illumina databases. Their base-draft FASTAs and exact historical databases were unlocated. The stated ENA project contains a CAST/EiJ Illumina WGS BAM under ERR9880601; its other C57BL records include distinct strains. The article gives no parental Illumina run crosswalk. Supply the original draft/strain combinations, parental databases or matched WGS read accessions and counting thresholds to recalculate Table 1. The chromosome results in the receipt describe the separate final-assembly check. [ENA CAST read record](https://www.ebi.ac.uk/ena/browser/view/ERR9880601)

## P235 — parental short-read databases for human trio phasing

The mucin study analyzed 47 previously released HPRC samples and 57 HGSVC samples. For the three HGSVC trios the authors counted parental short reads with Yak v0.1 and passed both databases into Hifiasm. The other 54 HGSVC samples used pseudophasing. Table S2 identifies the three trios, six original haplotype BioProjects and six assembly N50s. The methods give Hifiasm 0.15.1, while Table S2 gives 0.15.2. We checked both source tags. Their binaries identify themselves as 0.15.1-r328 and 0.15.1-r334, respectively. The former returns exit 1 from its version command; all four assembly commands returned 0. [Article](https://doi.org/10.1016/j.ajhg.2024.06.007) · [Supplementary Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx) · [Yak v0.1 source](https://github.com/lh3/yak/tree/76db8e84c8435dd0aa18c93e06e85bcc0728ba72)

We identified the six parents in the public 1000 Genomes pedigree and used their archived high-coverage short reads from GRCh38 chr11:1,000,001–1,400,000, spanning MUC5AC and MUC5B. Each parent's 31-mer database used a 2²⁴-bit Bloom filter, four hashes and a second pass over the same reads. Direct Yak r56, packaged upstream and native Java agreed on all 2,699,491 stored hash/count entries across the six databases. The authors' historical full-depth count options and original database bytes were unavailable. [1000 Genomes pedigree and run lists](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/)

All six N50 values, recalculated from the entire deposited FASTAs, matched Table S2 to its published 0.01 Mb precision. Five haplotypes had primary alignments spanning all 400,000 query bases. For the sixth, two primary segments covered 398,051 bases. The paper labels the deposited assemblies haplotype 1 and haplotype 2. [HGSVC released resources](https://www.internationalgenome.org/data-portal/data-collection/hgsvc3) · [Study comparison](STUDY-COMPARISON.json)

The separate bounded Hifiasm validation used 523 public HG00514 HiFi records from the homologous CHM13v2 interval and both corresponding parental short-read databases. For each historical source tag, native and direct Yak databases produced byte-identical files for both haplotype contigs and both unitig graphs. Each newly assembled haplotype aligned over the full corresponding published interval. The same-numbered comparisons had 99.910–99.964% matching alignment columns and the opposite-numbered comparisons had 98.691–98.745%. The comparison uses a later HGSVC3 HiFi source and a regional assembly. Reproducing the historical whole-genome phasing requires the exact original child read sets, full parental databases and run settings. All inputs used here were publicly released by HGSVC or 1000 Genomes. [Public HiFi alignments](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/20250307_Alignments_HiFi_T2T/)

## Restore and repeat

The reference manifest identifies each public source and immutable GCS generation. Restore into a new directory by running each `objects[].restore` argument array there, then verify its SHA-256 and size. The original public genome assemblies and bounded sequencing inputs can be retrieved directly from their source accessions with the preparation script. Keep those full inputs and resulting sample-level files in your authorized analysis directory. [Reference recovery](STUDY-REFERENCES.json) · [Source retrieval and interval selection](../../../tools/literature/yak/study_prepare.py)

From the project root, point `$REFS` at the restored references, `$YAK` at the directory containing `r56/bin/yak` and `r66/bin/yak`, `$STUDY` at a new private directory and `$JAR` at the validated package. Use a minimap2 executable for `$MINIMAP2`. The original workflow also needs samtools, curl, gzip, Python with NumPy and openpyxl, GNU make and a C/C++ compiler. Unpack both pinned Hifiasm source archives below `$HIFIASM_SRC`, retain each original commit directory name, and run `make -j4` in each.

```sh
tools=tools/literature/yak
python "$tools/study_prepare.py" --study "$STUDY" --sources "$REFS" --minimap2 "$MINIMAP2"
for paper in P164 P235; do
  python "$tools/study_compare.py" --paper "$paper" --study "$STUDY" --sources "$REFS" \
    --jar "$JAR" --runtime "$YAK" --output "$STUDY/$paper-counts"
done
python "$tools/study_haplotypes.py" --study "$STUDY" --out "$STUDY/P235-regions"
python "$tools/study_hifiasm.py" --study "$STUDY" --source "$HIFIASM_SRC" --out "$STUDY/P235-hifiasm"
python "$tools/study_locus.py" --study "$STUDY" --mapper "$MINIMAP2" --out "$STUDY/P235-assembly-comparison"
python "$tools/study_aggregate.py" --study "$STUDY" --sources "$REFS" --out "$STUDY/public-aggregate.json"
```

A missing input, failed external command or mismatched database stops the study driver. Use the reported path or accession to restore the input, then retry that step in a fresh output directory. The comparison never substitutes a missing historical draft or counts absent published results as reproduced.
