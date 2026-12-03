# Reproduce the TNNT1 qualification

Use Linux x86-64 and a new working directory. Restore the twelve inputs using the generation-pinned commands in `REFERENCE-GCS.json`. Compare each file’s SHA-256 with its manifest entry. The commands below use the unpacked files and the installed prefixes `MODERN` and `LEGACY` from the [command guide](../../locityper.md).

## Extract the single locus

```sh
tar xzf db.tar.gz db/loci/TNNT1
tar xzf bg-1kgp.tar.gz illumina-1kgp/HG00096
tar xzf locityper-benchmarking.tar.gz locityper-benchmarking/trio_conc.csv.gz
gzip -dc chr19.fa.gz > chr19.fa
"$MODERN/bin/samtools" faidx chr19.fa
```

The restored BAM and BAI contain the GRCh38 interval `chr19:55112698-55169206` from public 1000 Genomes run ERR3240114. Its reference chromosome has sequence MD5 `85f9f4fc152c58cb7913c06d6b98573a`. The reference manifest records the source CRAM and the extraction command. Restricting reads to this interval can lose unmapped reads and mates.

## Compare the upstream commands

```sh
export PATH="$MODERN/bin:$PATH"
locityper align -i db/loci/TNNT1/haplotypes.fa.gz -A -@ 2 -o TNNT1.paf
locityper genotype -a HG00096.TNNT1.bam -p illumina-1kgp/HG00096 -d db -@ 2 -s 1977 -o direct
```

For the historical runtime, use its paired FASTQ interface. The public 0.17–0.18 database omits the legacy all-haplotypes FASTA. Construct a compatible panel with the historical `add` command. This technical comparison uses chromosome 19 for k-mer counts, the 86 published unique haplotypes, and a deposited sample background. These choices are specific to this comparison.

```sh
export PATH="$LEGACY/bin:$PATH"
samtools collate -O -u HG00096.TNNT1.bam | samtools fastq -1 legacy_R1.fq.gz -2 legacy_R2.fq.gz -0 /dev/null -s legacy_single.fq.gz -n -
jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len 25 --threads 2 --size 64M --output chr19.jf chr19.fa
locityper add -d legacy-db -r chr19.fa -j chr19.jf -l TNNT1 chr19:55132699-55149206 db/loci/TNNT1/haplotypes.fa.gz -a 0 -@ 2
locityper genotype -p illumina-1kgp/HG00096 -d legacy-db -i legacy_R1.fq.gz legacy_R2.fq.gz -o legacy-regenotype --subset-loci TNNT1 -@ 2 -s 1977
```

Run the four packaged operations from the command guide with the same inputs and settings. Use the output names `final-genotype`, `final-legacy`, `final-align` and `final-trio`. For the native trio workflow pass `--paf TNNT1.paf --calls 1kgp_genotypes.csv.gz --pedigree trio.ped`.

The independent trio calculation uses the original Python scripts and their NumPy and tqdm dependencies. Extract the TNNT1 rows from the authors’ tab-separated cohort table. The full published trio comparison is included in the Zenodo benchmarking archive.

```sh
git clone --branch v0.18.0 --depth 1 https://github.com/tprodanov/locityper.git upstream
gzip -dc 1kgp_genotypes.csv.gz | awk -F '\t' '$1=="sample" || $2=="TNNT1"' > TNNT1.calls
python3 upstream/extra/trio_conc.py -i TNNT1.calls -p trio.ped -a TNNT1.paf -o upstream-trios.tsv
python3 /path/to/OmicsMatic/tools/literature/locityper/compare.py
```

The comparison script expects the packaged JAR in the working directory as `omicsmatic-0.4.1.jar`. It checks complete upstream call contents, every alignment row and all transmitted-haplotype and genotype rows. The article's supplement S5 reports 94 of 99 MUC5AC leave-one-out haplogroup genotypes in complete agreement. That published summary is outside this TNNT1 comparison. [Mucin study supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx) · [Public Locityper data](https://zenodo.org/records/15879519)
