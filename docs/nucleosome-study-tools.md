# Chromatin, peptide and mutation-spectrum methods

Five papers account for 11 reviewed tool uses. Biostrings appears in two papers, seqPattern in one and BSgenome in four. The four remaining observations identify how the nucleosome study used UCSC bigWigToWig, IRanges, FitHiChIP and AlphaFold.

## Nucleosome study (P013)

| Tool | What the authors did | Inputs or interpretation |
| --- | --- | --- |
| UCSC bigWigToWig | Converted normalized ChIP-seq and ATAC-seq bigWigs into WIG for wig2bed and BEDOPS analysis. | bamCoverage produced the normalized tracks. BEDOPS quantified density under peaks. |
| IRanges | Expanded one-base nucleosome dyads into 160-base fragments and constructed larger windows for heat maps and positional density plots. | Use the window definition for the specific figure. |
| BSgenome | Retrieved positive-strand sequence for the nucleosome ranges with `getSeq`. | The paper refers to “BSgenomes” and gives no package version. |
| Biostrings | Applied `reverseComplement` to position-weight matrices to count and visualize reverse-oriented motifs. | The matrix represented a motif. The genomic sequences came from a different package. |
| seqPattern | Used `motifScanHits` for counts and `plotMotifOccurrenceAverage` for positional density. | Match thresholds and smoothing windows differed between the single-nucleosome and array analyses. |
| FitHiChIP | Called loops connecting transcription-factor binding sites from Micro-C contact matrices and MACS2 broad peaks. | The paper specifies 1-kb bins, coverage-bias regression, a 0.01 q-value and merged interactions. |
| AlphaFold | Predicted a MYC/MAX–TFAP2C complex from the human DNA-binding domains using AlphaFold-Multimer on COSMIC2. | PyMOL aligned the prediction to an experimental structure. The project’s AlphaFold database lookup supplies precomputed structures. |

The read-density, motif-position, Micro-C and structure-visualization subsections describe these operations. [P013 full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/)

## Other study uses

| Paper | Package | What the authors did |
| --- | --- | --- |
| P051, mouse neutrophils | BSgenome.Mmusculus.UCSC.mm10 | Supplied the mouse reference for motif annotation in accessible peaks and for per-cell chromVAR activity scores. The reported version 1.28.0 is chromVAR’s. |
| P097, plasma proteomics GWAS | Biostrings 2.60.2 | Aligned measured peptides to corresponding protein sequences after DIA-NN quantification. The authors plotted protein coverage against peptide detection rates. The text leaves the alignment function and settings unspecified. |
| P139, enhancer communication | BSgenome.Hsapiens.UCSC.hg19 1.4.3 | Identified the human hg19 genome reference in the comparison of enhancer pairs within chromatin domains. The coordinate-conversion engine is unspecified. |
| P146, skin mutation spectra | BSgenome 1.60.0 | Supplied reference sequence context alongside MutationalPatterns 3.4.0 for trinucleotide and pentanucleotide psoralen mutation spectra. The separate strand-bias analysis used TxDb gene definitions. |

The source records include the full-text hashes, named paragraphs and reported versions. [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) · [P097](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/) · [P139](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525195/) · [P146](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632143/) · [Catalog evidence](literature/nucleosome-study/SOURCE-ROLES.json)

## Warnings and required inputs

The review establishes which tools the papers used. Qualifying the three newly cataloged packages requires comparison against the cited operations with matching genome data, motif matrices or peptide–protein inputs. For P013, replaying a model prediction requires AlphaFold-Multimer. Replaying the loop calls requires the corresponding Micro-C contact matrices, peak calls and FitHiChIP configuration. The paper provides no software version for its named converter.
