# P177 companion software across the 250-paper cohort

P177 names four R packages in addition to TEMR and TwoSampleMR. Its seven released simulation scripts all call `MendelianRandomization::mr_input` and `MendelianRandomization::mr_ivw` for the comparator. The paper states that ggplot2, plinkbinr and ieugwasr were used, without assigning them to a particular operation. The TEMR package itself imports MASS and stats4. [P177 paper](https://doi.org/10.1016/j.ajhg.2024.11.006) · [Original simulations](https://github.com/hhoulei/TEMR_Simul/tree/b4cccda71ff1d2848184473cfdb2394e8d1dcbf9) · [TEMR namespace](https://github.com/hhoulei/TEMR/blob/6566f33527c6e575aaced2840518c1a11aaa2957/NAMESPACE)

We verified all 250 article XML checksums and inspected 17 files from pinned author repositories. Each paper counts once per tool. Literal matches include bibliography and software-list mentions. The candidate count also includes a resolved alias and an additional plotting study identified from released code. The 46 applied-use observations comprise 40 identified operations and six explicit package-use declarations with unspecified tasks. Two additional mentions were excluded. [Per-paper roles, source locations, code links and digests](COMPANION-TOOLS.json)

| Tool | Literal article matches | Candidate papers | Identified operations | Used, task unspecified | Resource or wrapper citation only |
| --- | ---: | ---: | ---: | ---: | ---: |
| ggplot2 | 40 | 42 | 37 | 4 | 1 |
| MendelianRandomization | 4 | 4 | 3 | 0 | 1 |
| plinkbinr | 1 | 1 | 0 | 1 | 0 |
| ieugwasr | 1 | 1 | 0 | 1 | 0 |

P129 calls its plotting package “ggplot.” Its figure notebook explicitly imports ggplot2 and draws precision–recall and other charts. P133 cites survminer for survival analysis, while a separate Extended Data Fig. 9 script directly uses ggplot2 for a volcano plot. P189's GO and KEGG scripts use ggplot2 even though the article XML contains no literal mention. P220 identifies survminer for Kaplan–Meier curves; ggplot2 appears in that package's citation. P101, P120, P162 and P177 report ggplot2 use without identifying a specific plot in the inspected evidence. [P129 figure notebook](https://github.com/mskilab/loose_ends_2023/blob/f68a5d7f539970b80650b0fb160b4ad3e6a17aa6/notebooks/figures.ipynb) · [P133 volcano plot](https://github.com/haolongli87/ptges3_resources/blob/3aeb503348e52b1f0b88d47839427380250c0ea5/atacseq_sgPTGES3/scripts/04_volcanoplot_extended_data_fig_9.R) · [P189 GO plot](https://github.com/Feidani/PCOS_Drug_targets/blob/5269424e435931b583d52d5cc25eb37e9ea2f7ea/GOplot.R)

P135 names MendelianRandomization 0.7.0 for its forearm-fracture MR analyses, alongside MR-PRESSO. P239 explicitly assigns LD-aware inverse-variance-weighted cis-protein MR to MendelianRandomization. P189 lists a MendelianRandomization archive as a resource. Its primary cis-MR script loads TwoSampleMR, harmonizes the data and calls `mr`. [P135 study](https://doi.org/10.1038/s41588-023-01527-3) · [P239 study](https://doi.org/10.1016/j.ajhg.2025.06.014) · [P189 MR code](https://github.com/Feidani/PCOS_Drug_targets/blob/5269424e435931b583d52d5cc25eb37e9ea2f7ea/2_sample_MR.R)

## Handover priorities

1. **ggplot2 has the widest confirmed use.** Prioritize a tested plotting command for the recurring public heatmap, box plot, scatter/density and volcano plots. P064, P129, P133 and P189 provide author-script comparison targets. Check plotted data, scales, grouping, transformations and outlier definitions before crediting individual figures.
2. **MendelianRandomization has three documented MR roles.** P177 provides an explicit simulator comparison. P239 adds correlated-instrument MR. Qualify both operations against their original R results with the stated LD handling. Preserve P135's separate MR-PRESSO attribution.
3. **plinkbinr and ieugwasr have only package-level evidence.** Seek identifiable original invocations before choosing which wrapper operation to implement or assigning these packages a study-specific analysis.

## Replay

Run from the project root with the XML gzip cache used to freeze `papers.json`. Both output paths must be new. The sources command inspects the 17 fixed author files as text. A corpus-only recheck can use the published JSON as the source receipt.

```sh
python tools/literature/temr/companion_audit.py sources --out author-files.json
python tools/literature/temr/companion_audit.py review \
  --papers docs/literature/omics-2023-2026/papers.json --xml "$XML_CACHE" \
  --source-receipt author-files.json --out companion-audit.json
```
