# ADMIXTOOLS2 in the 250-paper cohort

Two papers attribute a population-history analysis to the R implementation. Neither gives the exact package revision. The software comparisons here use the public tag `v2.0.1`, which installs `admixtools` 2.0.0. All 250 original JATS records were checked against the fixed cohort. The supplement review covers 513 pages across 17 PDFs, including OCR for 28 pages. [Article roles and exact paragraph anchors](SOURCE-ROLES.json) · [Supplement screen](../admixtools/SUPPLEMENT-SCREEN.json) · [Original software comparisons](ORIGINAL.md)

| Paper | What the source documents | What was checked |
| --- | --- | --- |
| P071, Shimao population history | Methods paragraph 36 names the R graph search and describes population-specific constraints. It also describes the separately cataloged original C qpGraph analysis. | The public OMIX and AADR data yielded 4,536 matching candidate graphs across 13 direct and packaged searches. The four printed topologies gave different refitted scores. Historical seeds and complete search histories are unavailable. [Study analysis](SHIMAO.md) · [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) |
| P180, Armenian population history | Methods paragraph 19 assigns qpGraph, graph search, qpAdm and qpWave to ADMIXTOOLS2. | The two printed Figure 5 panels independently yield the same 36 directed edges. Original and packaged R operations agreed on all 16 fitted models. The reconstructed qpAdm Levantine weights of 77.1% and 72.0% differ from the printed 60%. [Study analysis](P180.md) · [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) |

P025 lists the R package `admixtools` version 2.0.0 in the Reporting Summary. The paper and supplement separately identify several original C programs and the R wrapper `admixr`. The specific operation performed with the listed ADMIXTOOLS2 installation is undocumented. The catalog therefore records two R-package applications. [P025 source review](P025.md) · [Original C applications](../admixtools/PAPERS.md)

P041 identifies version 5.1 of the original program suite. P149 cites an f3 method without identifying the executable. P002 supplies a bibliographic citation to the original method. [Source audit](SOURCE-ROLES.json)
