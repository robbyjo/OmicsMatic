# hapROH in the 250-paper review

Two Nature studies ran hapROH. The ancIBD methods paper cited the underlying ROH research for genetic expectations and transition modeling. Its IBD analyses used ancIBD. [Checksum-verified census of 250 full texts](SOURCE-ROLES.json)

## Shimao (P071)

The authors called runs of homozygosity (ROH) on ancient Chinese genomes, summarized short and long runs to study parental relatedness, and plotted the observed and expected lengths. Supplementary Table 14 includes 171 individuals with at least 29,000 covered SNPs. Of 122 high-confidence individuals (strictly above 400,000 covered SNPs), 45 had a run longer than 4 cM. Of 49 lower-confidence individuals, 22 had one. The other 104 participants each had a reported zero. Extended Data Fig. 5a depicts the high-coverage study groups. Fig. 5b shows three individual length histograms with theoretical parental-relationship curves. [Paper and supplements](https://doi.org/10.1038/s41586-025-09799-x)

| Published cumulative threshold | Runs, all 171 | Total length (cM) |
| --- | ---: | ---: |
| >4 cM | 157 | 1,727.677606 |
| >8 cM | 59 | 1,231.847424 |
| >12 cM | 48 | 1,119.816707 |
| >20 cM | 25 | 768.985707 |

All 171 workbook rows passed cross-checks of sample identity, cumulative counts, lengths, maxima and zero-call status. Their released OMIX007494 genotype identifiers were mapped using Table 14 and the sample alias table. The autosome panels retained 1,101,064 source positions matching the phased reference. Five people were selected prospectively by the three largest published sums above 20 cM, plus the highest- and lowest-coverage zero-call controls. Upstream hapROH 0.70 ran independently on all 22 chromosomes for each person, with the author-distributed phased reference and deterministic recorded seeds. [Workbook and reference checksums](STUDY-REFERENCES.json) · [Genotype selection and hashes](STUDY-P071-TARGETS.json)

**All 45 published measures for these five people matched** at the six-decimal cM precision of the table with the individual-summary density filter of strictly greater than 50 SNPs/cM. These measures comprise the longest ROH, four cumulative sums and four counts for each person. The low-coverage positive control X1121 distinguished the filters. Omitting the density filter increased the largest threshold-specific sum discrepancy to 13.607490 cM. Using the cohort-wrapper default of strictly greater than 100 SNPs/cM increased it to 211.635302 cM. The paper does not give this numerical density setting. The match establishes the setting for these five published records. [Original replay, workbook and filter comparison](STUDY-PRIMARY.json) · [Upstream summarization](https://github.com/hringbauer/hapROH/blob/v0.70/package/hapsburg/PackagesSupport/pp_individual_roh_csvs.py)

## Ranis and Zlatý kůň (P025)

The study applied hapROH to 1240k capture-site genotypes from low- and high-coverage ancient genomes. Supplementary Fig. 7.6 compares 12 observed four-class length distributions with pedigree and population expectations. Fig. 7.7 displays chromosome-level calls. The authors also ran a separate high-coverage homozygosity-by-descent analysis of Ranis13 and Zlatý kůň. Its segment calls and estimates have a different method and input. [Paper and supplements](https://doi.org/10.1038/s41586-024-08420-x)

Supplementary Table **8.2**, on physical PDF page 54, reports a recent diploid effective population size of 299.7 (241.9–374.0) for 4–20 cM, 310.3 (250.4–393.0) for 4–16 cM, 319.0 (253.9–406.3) for 4–12 cM, and 319.0 (250.4–417.7) for 4–8 cM. The main text points to Table 8.1, which contains pairwise IBD results. [Publisher supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/41586_2024_8420_MOESM1_ESM.pdf) · [Effective-size verification](METHOD.md)

We measured the four plotted bins for each of the 12 observed individuals and nine expectation bars in Fig. 7.6. The six printed axis ticks gave approximately 1.60 pixels/cM. The values carry approximately 2 cM per-bin reading uncertainty. A zero includes any unresolved fill. The original study’s Edmond alternative no-singleton callset supplies Ranis13 and Zlatý kůň; 590,420 of its variant positions intersect the reference. We ran all 44 autosomes. At greater than 50 SNPs/cM, one of eight reconstructed length classes was within 2 cM of the printed figure; the largest absolute discrepancy was 26.550397 cM. This establishes that the command runs on both deposited genomes and quantifies the consequences of using a different callset. [Original dataset](https://doi.org/10.17617/3.EGKV28) · [Target checksums](STUDY-P025-TARGETS.json) · [Digitized bars and alternate-callset comparison](STUDY-PRIMARY.json)

The later AADR v66.p1 1240K release supplies independent target calls. Fourteen relevant individual records were fetched twice from the original public Harvard file using size-, ETag- and range-checked reads. The planned 11 figure-matched genome comparisons exclude the pooled Ranis12_deam bar. Three of its four constituent specimens have separate calls in the release and cannot reconstruct the authors’ four-specimen damage-filtered pool. [Harvard release](https://doi.org/10.7910/DVN/FFIDCW) · [Range verification and download scope](STUDY-AADR.json)

## Reproduce the comparisons

Restore the phased reference and unmodified supplements from the generation-pinned objects, and the public original study inputs from their listed depositions. Run `study_targets.py` for each paper, `study_batch.py` for the seven primary controls, and `study_published.py` for the published-table comparison. The pinned upstream runtime must provide hapROH 0.70; the analysis additionally requires PyMuPDF, Pillow and openpyxl. The per-chromosome command passes the 4-cM final minimum used by the upstream individual wrapper. Direct chromosome calls default to 5 cM. All study inputs, genotype-derived per-marker arrays and detailed logs belong in the private study working directory. [Replay driver](../../../tools/literature/haproh/study_replay.py) · [Study comparison](../../../tools/literature/haproh/study_published.py)
