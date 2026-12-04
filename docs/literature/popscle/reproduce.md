# Reproduce the popscle comparison

Restore the generation-pinned GCS archive in the reference manifest. Verify the archive size, SHA-256 and each of its eleven members after extraction into `study/`. The public BAM slice uses real aligned reads and base qualities. The donors' imputed VCF, cell barcode list and published whole-data assignments come from the demuxlet authors' Figure 2 repository. [Public RNA-seq alignment accession](https://www.ncbi.nlm.nih.gov/sra/SRR5398235) · [Original Figure 2 files](https://github.com/yelabucsf/demuxlet_paper_code/tree/ec493d3a4fdb78a1141588c196358dfab1030935/fig2) · [Reference manifest](REFERENCE-GCS.json)

The preparation script selects 384 of the 3,639 published barcodes by ascending SHA-256, before looking at their donor calls. It streams alignments in chr1:1–50,000,000 (GRCh37), keeping reads with the selected CB tags. The release panel contains 600,174 alignments. For the separate pileup sites file, bcftools computes AC, AN and AF from the published donor genotypes. Use the three original member files and `python tools/literature/popscle_real_panel.py study` to reconstruct the subset. BAM compression and indexes can differ with the samtools version. The pinned archive restores the exact bytes used for testing.

```sh
python3.12 tools/literature/install_popscle.py --home "$HOME/popscle-beta"
./gradlew test --tests org.jlinalg.cli.PopscleCliTest executableJar
python3 tools/literature/popscle_compare.py build/cli/omicsmatic-0.4.1.jar \
  "$HOME/popscle-beta" study new-comparison > qualification.json
```

The comparator uses samtools, bcftools, bgzip and tabix to construct the known mixture. It invokes the packaged Java entry point and the original executable independently, compares every field in the droplet and pileup tables, and verifies all cluster genotype records. It checks named donors, doublet pair membership, the ambiguous barcode, and anonymous clusters up to label permutation. For the liver study settings it tests a 40-donor panel, the 999/1,000 expression UMI boundary, read qualities, MAC and missing genotype filters. It tests eight candidate donors for the P192 settings. A deliberately incomplete GP panel must generate the same diagnostic table as direct upstream execution and withhold results. The separate complete-site GP and PL runs exercise valid inference. [Qualification](QUALIFICATION.json)
