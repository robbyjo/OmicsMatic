# NucFreq assembly quality checks

NucFreq measures how reads aligned to an assembly support each nucleotide at each position. Elevated support for a second base can flag a region for inspection.

## Examine a region

```sh
java -jar omicsmatic.jar nucfreq count --input reads-to-haplotype.bam --regions contig1:10000-20000 --out qc
java -jar omicsmatic.jar nucfreq count --input reads-to-haplotype.bam --bed regions.bed --minobed 0 --out qc-all
```

Use a coordinate-sorted BAM aligned to the **same assembly and haplotype** used for the coordinates, with its matching BAI or CSI. Both BED and `contig:start-end` inputs use zero-based, end-exclusive coordinates. Comma-separated intervals and BED rows retain their input order, including overlaps. Inline intervals come first when both are given.

* `counts.tsv` gives the region group, contig, zero-based position, A/C/G/T counts and all four counts in descending order. A zero at an uncovered position is meaningful. The calculation includes all contributing aligned A/C/G/T observations without a base-quality, mapping-quality or SAM-flag filter. Supply an already filtered BAM if the analysis calls for one.
* `discordant.bed` gives the two highest counts where the second count meets `--minobed`. The default is two. The original program writes **identical start and end coordinates**. Convert them to one-base intervals explicitly before using software that requires positive BED widths.
* `nucleotide-frequencies.svg` shows the two highest counts across each interval. Use `--freey true` for per-panel scaling, `--zerostart true` for relative axis labels, or `--ylim N` for a chosen depth limit.

Without specified intervals the native command uses the observed alignment spans. Its `--all true` mode extends the span to the declared contig length for observed references.

## Run the original NucPlot.py

```sh
java -jar omicsmatic.jar nucfreq original --input reads-to-haplotype.bam --regions contig1:10000-20000 --format png --dpi 150 --out original-qc
```

OmicsMatic bundles the unmodified plotting script and MIT license from the repository revision available when the paper appeared. The script is byte-identical to v0.1. It requires Python with NumPy, pandas, pysam, matplotlib and seaborn. Select the interpreter with `--python`. The output includes `nucfreq.png` (or SVG/PDF), `discordant.bed`, the runtime package versions and the original process log. [Upstream revision and license](https://github.com/vollgerlab/NucFreq/tree/f90aa6d31fdff09d3f9334ecd8b2535becfa9a63)

The original operation supports repeat annotations, clipping and PSV overlays through `--repeatmasker`, `--soft true` and `--psvsites`. See `nucfreq --help` for figure controls. With pysam 0.23.3 the historical `-a` flag can raise an overflow error because the script supplies 2³¹ as the interval end. To inspect a full contig, give its actual length explicitly, for example `--regions contig1:0-20000` for a 20,000-base contig.

**Exit 3 means the run was skipped.** Restore the missing input, generate a matching index with `samtools index`, or install the listed Python dependencies and select the interpreter. **Exit 2 means the analysis failed.** Read `WARNINGS.md` and `original.log`, check the reported contig, interval or plotting error, and retry in a new directory. A successful run with a header-only BED means no position met the chosen threshold.

## Paper context

P235 used NucFreq and Flagger to screen the approximately 160-kb MUC5AC/MUC5B region in phased human assemblies. The authors also inspected alignments with SafFire. They report 206 continuous haplotypes out of 208 and identify two fragmented haplotypes. The NucFreq version, command, threshold and individual calls remain unspecified. [AJHG article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/)

## Public study data

We evaluated HG00438 on 153,914 bases of maternal sequence and 153,848 bases of paternal sequence across MUC5AC/MUC5B. With the original script and a second-base cutoff of two, the 2021 HPRC haploid alignments yielded 58 positions on each haplotype. An independently released 2025 diploid alignment yielded six on each. The two sets of counts describe different input alignments. The study does not identify either as its exact run or provide sample-level NucFreq calls for comparison. [HG00438 HPRC assemblies](https://github.com/human-pangenomics/HPP_Year1_Assemblies) · [P235 study](https://doi.org/10.1016/j.ajhg.2024.06.007)
