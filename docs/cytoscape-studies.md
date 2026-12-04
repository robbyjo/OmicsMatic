# Cytoscape in five human omics studies

OmicsMatic exports GraphML from its network analyses. The five papers used Cytoscape for specific visualization or app operations. Four report a Cytoscape version. [Network command](vignettes/network-followup.md) · [All named Methods and supplement paragraphs](literature/cytoscape/SOURCE-ROLES.json)

| Paper | Cytoscape | Use in the paper |
| --- | --- | --- |
| P032 | 3.8.2 | The bulk RNA-seq Methods name Cytoscape 3.8.2 for displaying the apoptosis pathway after pathway enrichment. In the mass-spectrometry analysis the authors also used Cytoscape to show candidate protein interactions, adding links from STRING. They selected interactions using SAINTexpress and quantified changes with MSstats. [Paper](https://doi.org/10.1038/s41586-024-08314-y) |
| P038 | 3.10.3 | The authors generated reduced node and edge tables from BLASTp protein-similarity graphs for display in Cytoscape 3.10.3. Supplementary Data 1–3 contain interactive Cytoscape sessions, including a graph of 2,029 human proteins coloured by bitscore, and two views of 2,000 proteins coloured by bitscore and depth or by superkingdom. [Paper](https://doi.org/10.1038/s41586-026-10993-8) |
| P046 | Unreported | The authors used cell-type-specific footprint predictions and mapped target genes for each transcription factor. They displayed each factor's network in Cytoscape, restricting the display to differentially expressed genes. [Paper](https://doi.org/10.1038/s41586-026-10987-6) |
| P098 | 3.9 | The authors imported node and edge tables into Cytoscape 3.9 for Gene Ontology biological processes from their ten highest-ranked clusters. Edges connected terms with Jaccard similarity greater than 0.5. Edge width encoded similarity, and larger nodes indicated stronger enrichment by adjusted P value. [Paper](https://doi.org/10.1038/s41588-026-02745-1) |
| P155 | 3.10.3 | The authors used the STRING application within Cytoscape 3.10.3 for network analysis of predicted associations among genes in their ChIP-seq and regulated-gene analysis. They used the R package circlize for a separate circular display. [Paper](https://doi.org/10.1038/s41588-025-02389-7) |

For a saved session, open the original session file in the matching Cytoscape release. The P038 supplementary archive provides three such sessions. For P155, use the STRING app with the relevant gene identifiers. The paper omits the app version and query settings. [P038 supplement](https://doi.org/10.1038/s41586-026-10993-8) · [P155 Methods](https://doi.org/10.1038/s41588-025-02389-7)
