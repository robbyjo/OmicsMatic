# Mitochondrial contamination in two ancient human DNA studies

The original Perl program and the packaged `contammix counts` command produced identical files across seven real human mitochondrial read controls. Each control used an independently reconstructed sample consensus and the 311-genome reference panel. The complete files contained 12,012 read records.

## Published results

The southern African study reported authenticity and its 2.5th and 97.5th percentiles in Supplementary Data File 1. Subtract each fraction from one and reverse the interval endpoints to express contamination. Across 28 estimates the median was 1.5%, and three point estimates exceeded 5%. The dagger marks the 14 estimates based on blunt-end libraries. Those had a median of 0.55%. The other 14 had a median of 1.7%. [P045 article and supplementary data](https://www.nature.com/articles/s41586-025-09811-4)

The Shimao study reported separate original and filtered mitochondrial estimates in Supplementary Table S1. Of 207 individuals, 47 had an original value and 172 had a filtered value. Their respective medians were 2.8% and 0.8%. Only 12 individuals had both measurements. Within those 12, the median change after filtering was −4.95 percentage points. The authors' “(c)” annotations were counted separately from comparisons against 5%. [P071 article and supplementary data](https://www.nature.com/articles/s41586-025-09799-x) · [Workbook aggregates](STUDY-AUTHOR-AGGREGATES.json)

## Empirical controls

**P045.** Six public ENA BAMs have indexed mitochondrial regions. ENA sample aliases, submitted BAM prefixes and the published laboratory identifiers agreed for all six. Each published estimate lacks the blunt-end marker. We selected damage-repaired reads (RG `dr`) as a reconstruction choice. The authors named contamMix. Their exact M/N files, panel alignment, chain settings and software release were unavailable. [ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJEB98562) · [ENA index checksums](../haplogrep2/STUDY-SOURCES.json)

**P071.** The four archive-verified BAMs contained 4,390 mapped primary, QC-passing, nonduplicate MT reads. Three binary dictionaries contained a 16,569-base MT contig and one contained a 17,569-base MT contig. Only one BAM contained the 2,000 reads required for the control. It used the 16,569-base dictionary. We discarded the deposited coordinates and aligned its sequences to NC_012920.1 before reconstructing its consensus. The four archive identifiers have no verified correspondence to individuals in the workbook. The published mitochondrial assemblies are separately available. [GSA-Human study](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA008688) · [GenBase and Genome Warehouse inputs](../haplogrep2/STUDY-SOURCES.json)

SAMtools built coordinate-preserving consensuses using MAPQ and base quality of at least 30, depth of at least three and at least 75% support. Insertions were omitted and consensus deletions were masked. MAFFT 7.526 added rCRS to the existing panel alignment. We required the ungapped added sequence to equal all 16,569 rCRS bases, including its N, and checked all 311 ungapped panel sequences. Each observed consensus was projected through those verified coordinates.

We selected 2,000 reads from each qualified input by ranking complete FASTQ records by SHA-256. BWA 0.7.17-r1188 remapped them to the reconstructed consensus with `aln -l 16500 -n 0.01 -o 2` followed by `samse`. Original Perl and Java used MAPQ 30 and no base-quality cutoff during counting. P045 used zero terminal trimming. P071 used five bases per end. Reproducing a publication's full estimate would additionally require the authors' original inputs and settings.

## Sampler comparison

All 312-template count files were analyzed with two chains of 2,000 iterations, seed 11, one worker and Dirichlet alpha 0.1. Across all 28,000 paired draws the largest absolute differences were 1.11 × 10⁻¹⁶ for authenticity and 4.09 × 10⁻¹² for log likelihood. The comparison tolerances were 2 × 10⁻¹² and 10⁻⁶. Five linked P045 controls met the declared upper Gelman diagnostic threshold of 1.05. Their median absolute difference between the reconstructed MAP and the published point estimate was 0.713 percentage points. One P045 control and the unlinked P071 control exceeded the diagnostic threshold. [Empirical results](STUDY-EMPIRICAL.json)

## Recovery and verification

The inventory records the provenance, size and SHA-256 of six supplementary files, the rCRS FASTA, the ENA alias response and the 311-genome panel. Restore them with `python3 tools/literature/contammix/study_references.py --inventory docs/literature/contammix/STUDY-REFERENCES.json --out refs`. Regenerate the workbook summaries using openpyxl and `python3 tools/literature/contammix/study_authors.py --refs refs --out authors.json`. [Generation-addressed references](STUDY-REFERENCES.json)

The private archive on the authorized Linux host retains the sample-level inputs, observed consensuses, alignments, counts, original and native traces and the original-adapter control. Verify the archive digest before restoring into a private directory. Each archived scientific file has its own entry in the private checksum manifest. [Private archive receipt](STUDY-RETENTION.json)

To reconstruct the read controls, work in a new mode-700 directory on the authorized Linux host. Use MAFFT 7.526 with `mafft --thread 2 --add refs/rcrs.fasta refs/mt311.fa > panel-anchor.fa`. The ordinary `--add` alignment retains the N at rCRS position 3107. The tested `--keeplength` alignment dropped it and failed the sequence-identity check. The programs below take explicit input paths and expose their full options with `--help`.

- Run `study_regions.py` with the HaploGrep2 ENA source inventory and `--out empirical`. Then run `study_reads.py` with that inventory, the restored aliases, the P045 workbook, both panel files, rCRS, BWA and the pinned `sam2mn.pl`.
- Run `study_shimao.py` on the verified ANGSD archive with `--dest empirical-p071` and the same panel and runtime. The archive SHA-256 is `b33787b3f148cbf7229f059745f88ef6876cfd66f3236eb29e82f221132bfd7e`. Keep the generated headers and run-level products private.
- Run `study_diagnostics.py` on the two input directories with the qualified JAR, original R runtime, its dependency library and `study_posterior.R`. Run `study_aggregate.py` to verify all counts and traces and produce the shareable aggregate. [Study analysis scripts](../../../tools/literature/contammix)
