# riboWaltz in the 250-paper catalog

Lee et al. used riboWaltz to estimate ribosome footprint offsets and evaluate three-nucleotide periodicity in *C. elegans*. P001 is the only documented application in the fixed 250-article corpus. Methods paragraph 37 cites riboWaltz. Extended Data Fig. 1j labels the plotted estimates as P-site positions. The Methods and GEO sample records describe placing the downstream A site before accumulating reads into codons. The article names Cutadapt 1.4.2 and Bowtie 1.3.1. The reporting summary says custom code is available on request. The accessible sources leave the riboWaltz version, selected extremity, numerical periodicity cutoff and complete original parameter files unspecified. [Article](https://doi.org/10.1038/s41586-025-10058-2) · [Reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC13043293.1/41586_2025_10058_MOESM2_ESM.pdf) · [GEO sample processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8196131) · [Corpus audit](SOURCE-ROLES.json)

## Published codon counts

All 12 deposited codon tables share one ordered set of 20,145 transcript sequences and 8,566,039 codon positions. The first study position is −7 and the annotated start is position zero. All 20,145 sequences have an in-frame stop followed by seven downstream triplets. We reconstructed the actual 21-nt-flanked reference ORFs from the deposited sequence columns. [GSE263661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263661) · [Full count and reference checks](STUDY-CODONS.json)

| Extended Data panel | Unit and replicate pair | Reported Pearson r | All deposited positions |
| --- | --- | ---: | ---: |
| 1f | Total, transcript | 0.995 | 0.995205 |
| 1g | Total, codon | 0.934 | 0.934453 |
| 1h | NAC-IP, transcript | 0.994 | 0.994057 |
| 1i | NAC-IP, codon | 0.921 | 0.921862 |

Three estimates reproduce the printed correlation at three decimal places. The fourth rounds to 0.922. Restricting it to coding codons gives 0.921852, and removing the first and last five coding codons gives 0.922006. The study specifies that five-codon restriction for its separate pause-score denominator. Its plotting script would be needed to establish the exact 1i selection and formatting. The subsequent binding-site analysis reports 4,425 qualifying wild-type transcripts and 2,578 binding events. Those are published downstream results. [Original figure in the article PDF, page 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC13043293.1/PMC13043293.1.pdf#page=15) · [Coordinate sensitivities](STUDY-CORRELATIONS.json)

## Re-estimating footprint offsets in the four figure libraries

We used the first 500,000 complete ENA reads from each original wild-type library. Total replicates are GSM8196131 and GSM8196132. NAC-IP replicates are GSM8196133 and GSM8196134. We reconstructed the authors' linker trim, one-base 5′ trim and unique forward Bowtie transcript alignment. The rRNA screen uses 22 annotated WBcel235 Ensembl release 114 rRNA transcripts and up to two mismatches because the original rRNA collection/settings are unavailable. We applied a 15-nt floor after the historical aligner rejected short reads. The floor, counts excluded from each length, selected run bytes, checksums and Bowtie diagnostics are recorded. Differences between these bounded prefixes and the full figure cannot identify the authors' original settings. [Run metadata](STUDY-RUN-SOURCES.json) · [Alignment census](STUDY-ALIGNMENTS.json)

The four libraries yielded 356,452 unique mapped footprints. We compared native Java to unmodified riboWaltz 2.0 on identical footprint data. The two automatic profiles also used the packaged original R caller starting from transcript-coordinate BAMs. All corresponding P-site placements, offset values and integer frame counts agreed, including repeated reads. The two automatic profiles yielded 292,160 sites at the displayed 27–31 nt lengths and 173,609 sites with the original software's 50% periodicity criterion. Frame proportions agreed to floating-point precision. [Source package](https://github.com/LabTranslationalArchitectomics/riboWaltz/tree/d28b561c97b5fb24a123fc06cd52f9a9b87920e4) · [Site and frame comparisons](STUDY-PACKAGE.json)

| Reconstruction | Corrected offsets matching Fig. 1j |
| --- | ---: |
| 27–31 nt, automatic extremity | 15 / 20 |
| 27–31 nt, forced 5′ | 17 / 20 |
| 27–31 nt, forced 3′ | 13 / 20 |
| 50% periodicity, automatic extremity | 12 / 13 comparable cells |

The 20 printed offsets cover five footprint lengths in four libraries. We calibrated each panel against its printed nucleotide ticks. All 20 black dotted library-wide guides are at 11 nt from the 5′ end. The colored solid lines for corrected per-length offsets are at 11 nt for 14 cells and at 12 nt for six. The color and line-type interpretation follows the upstream plotting function. [Measured figure coordinates](STUDY-FIGURE.json)

Applying those 20 solid-line offsets to the 292,160 real footprints reproduced P = 5′ coordinate + corrected offset and A = P + 3 for every record. Between 97.3% and 98.2% of these A-site assignments landed at a nonzero codon in the corresponding full deposited library. The raw correlations between bounded A-site counts and full counts ranged from 0.521 to 0.633. A control using P instead of A gave a higher correlation for each library. The authors' full per-read assignments would be necessary for an exact end-to-end A-site comparison. [Placement and shift controls](STUDY-PACKAGE.json)

## Reproduce the comparisons

Use the generation-specific restore commands in the reference manifest to populate `refs/` in a fresh stage. Create `analysis/`. The 38 digest-verified objects include all 12 original count tables, four bounded FASTQs and the original article materials. The private archive preserves the four real transcript BAMs, measured placements, direct R results, alignment diagnostics and figure-derived tables. [Reference generations](STUDY-REFERENCES.json) · [Archive and recovery](STUDY-PRIVATE-RETENTION.json)

1. Run `study_codons.py STAGE` and `study_correlations.py STAGE` with NumPy. Use `bowtie-build STAGE/analysis/reported-reference.fa STAGE/analysis/reported-reference`. Extract the pinned Cutadapt source into `STAGE/analysis/cutadapt-src` and run `python2.7 setup.py build` there. `study_fetch.py STAGE` can independently reread the four source prefixes and write their run metadata. `study_align.py STAGE --python2 /path/to/python2.7` uses Bowtie 1.3.1 and SAMtools.
2. Run `study_figure.py STAGE --pdfimages /path/to/pdfimages` with NumPy and Pillow. Run `Rscript study_original.R STAGE figure` and repeat with `periodicity`, `figure 5end` and `figure 3end` against riboWaltz 2.0.
3. Run `study_launch.py STAGE JAR --sha256 SHA` and repeat with `--extra-extremities`. `study_package.py STAGE JAR SHA` compares the source tables, applies the 20 published corrected offsets and measures placements against the deposited codons. The package SHA is in the numerical receipt. [Study programs](../../../tools/literature/ribowaltz)
