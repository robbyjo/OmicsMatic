# AlphaFold use in the frozen 250-paper review

Ten existing AlphaFold observations have primary-source support. The same 250 articles contain five additional body-text uses and two uses attributed only in figure captions. An abstract mention and a discussion of future work are contextual. A separate paper reports running ColabFold without naming its backend.

The review anchors each observation to the article XML and its original paragraph index or figure ID. It records model provenance when the authors identify it. A database entry, a prediction produced in the study and an unspecified predicted model are different levels of attribution. [Machine-readable source review](SOURCE-ROLES.json)

## Ten existing AlphaFold observations

**P006 · Use database structures for ligand docking and structural alignment.** The authors linked five AlphaFold Protein Structure Database entries. The human TULP3 model supplied a structure for AutoDock Vina, and the linked models also supported structural alignments. The paper identifies database entries. It does not specify the deposited model release or report running the predictor. Evidence is in article paragraphs 81, Extended Data Fig. 8, Extended Data Fig. 13. [Original article](https://doi.org/10.1038/s41586-024-08348-2)

**P012 · Interpret experimental structural data using AlphaFold2 predictions.** The malaria study reports a local AlphaFold2 installation. A methods passage specifies version 2.1.1 and describes the predictions' contribution to interpretation of cryo-EM data. The paper distinguishes predicted components from experimental structural observations. Evidence is in article paragraphs 14, 17, 42, 44, 45, 56, Fig. 3, Extended Data Fig. 7, Fig. 4. [Original article](https://doi.org/10.1038/s41586-023-06856-1)

**P026 · Compare structural predictions with experimental observations.** The bacterial defence study reports using AlphaFold2 and AlphaFold3. A separate methods passage credits ColabFold v1.5.2 for comparative modeling. The article names more than one prediction workflow. Its ColabFold version belongs to the wrapper. Evidence is in article paragraphs 13, 14, 39, 53, Extended Data Fig. 4, Extended Data Fig. 7, Extended Data Fig. 8. [Original article](https://doi.org/10.1038/s41586-024-08493-8)

**P027 · Assess proposed protein interactions using structural models.** The authors name AlphaFold3 and the AlphaFold Server for protein-interaction modeling. Extended Data Fig. 10 calls the illustrated model an AlphaFold Multimer prediction. The caption uses a generic multimer label. The methods identify the server and generation, and do not establish a second run of the earlier Multimer implementation. Evidence is in article paragraphs 12, 58, Extended Data Fig. 10. [Original article](https://doi.org/10.1038/s41586-025-09853-8)

**P030 · Use an AlphaFold model in interpretation of a cryo-EM structure.** The human LINE-1 study identifies a predicted AlphaFold model as a structural input for interpreting the experimental map. The named passages give neither the AlphaFold release nor the model's acquisition route. Both an author-run prediction and use of an existing model remain possible. Evidence is in article paragraphs 4, 27. [Original article](https://doi.org/10.1038/s41586-023-06933-5)

**P038 · Search archived protein structures for similarity to a known fold.** The authors downloaded the AlphaFold database on 20 July 2023 and screened its AlphaFold2 models for structural homology. They name TM-align for comparison and the afdb50-minimal Foldseek database for an additional search. The article's introductory mention and its discussion of an inverse AlphaFold problem are contextual. The dated download and search methods establish actual database use. Evidence is in article paragraphs 1, 2, 4, 5, 6, 7, 35, 40, 41, 42, 43, 56, 57, 61, Fig. 1, Extended Data Fig. 3, Extended Data Fig. 4, Extended Data Fig. 5, abstract. [Original article](https://doi.org/10.1038/s41586-026-10993-8)

**P052 · Interpret structural data using predicted models.** The synthetic assembly study reports AlphaFold3 server predictions and uses AlphaFold2 predictions in a separate comparison. It also attributes other comparative predictions to ESMFold. The source distinguishes the predictors. The AlphaFold2 comparison alone does not establish an AlphaFold database release or a fresh local run. Evidence is in article paragraphs 8, 25, 39, Extended Data Fig. 6, Extended Data Fig. 7. [Original article](https://doi.org/10.1038/s41586-026-10952-3)

**P089 · Interpret a lymphoma-associated RNA-processing complex using mixed structural sources.** Extended Data Fig. 8g attributes ZCCHC7 and PAPD5 models to AlphaFold. It identifies the MTR4 and RNA coordinates as PDB 7S7B in the same illustration. The paper does not identify the AlphaFold generation, acquisition route or a prediction of the entire experimental complex. Evidence is in article paragraphs 11, Extended Data Fig. 8. [Original article](https://doi.org/10.1038/s41588-023-01561-1)

**P133 · Model androgen receptor interactions with PTGES3.** The authors credit AlphaFold3 alongside experimental PDB structures. Figure 4 and Extended Data Fig. 7 identify models of the androgen receptor and PTGES3 interaction. The methods describe displaying pLDDT confidence. The structure comparisons and confidence displays provide computational evidence. The article reports its physical binding assays separately. Evidence is in article paragraphs 34, Fig. 4, Extended Data Fig. 7. [Original article](https://doi.org/10.1038/s41588-025-02388-8)

**P239 · Prepare structures and assess drug-binding sites.** The authors used AlphaFold3 and DiffDock in binding-site identification. They report generating AlphaFold3 structures for targets lacking experimental models, followed by Rosetta refinement, and describe an AlphaFold3 FADS1 model. The study assigns other docking and refinement steps to their own programs. The AlphaFold role is one part of the analysis. Evidence is in article paragraphs 19, 26. [Original article](https://doi.org/10.1016/j.ajhg.2025.06.014)

## Five additional body-text uses

**P001 · Interpret the chaperone interactions observed during translation.** The results and multiple figures credit AlphaFold models for structural comparisons involving the nascent polypeptide-associated complex. The article explicitly names multimer modeling. Multimer is the named model type. The paper does not give a numbered software release in the cited passages. Evidence is in article paragraphs 15, 21, Fig. 3, Extended Data Fig. 6, Fig. 6, Extended Data Fig. 9. [Original article](https://doi.org/10.1038/s41586-025-10058-2)

**P028 · Model apolipoprotein B100 and assess a possible protein complex.** The authors distinguish AlphaFold2 structure predictions for apoB100 from an AlphaFold3 server analysis of a potential complex. The methods identify ColabFold for the earlier prediction workflow. Paragraph 3 provides background. The results and methods give separate evidence of study use for the two generations. Evidence is in article paragraphs 3, 5, 7, 10, 11, 14, 15, 22, 23, 24, 26, Extended Data Fig. 5, Fig. 2, Extended Data Fig. 8, Extended Data Fig. 9, abstract. [Original article](https://doi.org/10.1038/s41586-024-08467-w)

**P029 · Assess a proposed interaction in a mitochondrial stress study.** The authors attribute their structural interaction model to AlphaFold3 in the results and Figure 5d. The source reports a model-based interpretation alongside the study's other experimental observations. Evidence is in article paragraphs 27, Fig. 5. [Original article](https://doi.org/10.1038/s41586-025-09834-x)

**P057 · Compare models with experimental structural observations.** The virology study explicitly reports using AlphaFold 3. The article and figure captions use the abbreviation AF3. This record credits structural modeling at the study level. Evidence is in article paragraphs 20, 21, 27, Fig. 3, Extended Data Fig. 8. [Original article](https://doi.org/10.1038/s41586-026-10937-2)

**P201 · Interpret DNM3 protein isoforms in a population splicing analysis.** The authors use AlphaFold predictions to interpret a DNM3 exon-skipping event and report little apparent structural impact. The article gives no AlphaFold generation or acquisition route. Its structural interpretation is distinct from its sQTL mapping. Evidence is in article paragraphs 29. [Original article](https://doi.org/10.1016/j.ajhg.2024.09.004)

## Two additional figure-caption uses

**P091 · Interpret a structural comparison in an FGFR kinase study.** Extended Data Fig. 4 explicitly attributes a structure prediction to AlphaFold2. The attribution is in the figure caption. It identifies the predictor generation but no software build or source coordinate archive. Evidence is in Extended Data Fig. 4. [Original article](https://doi.org/10.1038/s41588-025-02431-8)

**P218 · Illustrate the predicted helical structure of SNAPIN.** Figure 1 identifies a helical SNAPIN structure generated with AlphaFold and displays model confidence by residue. The caption does not establish the predictor release or whether the authors downloaded the model. Evidence is in Figure 1. [Original article](https://doi.org/10.1016/j.ajhg.2025.08.015)

## Context and related software

**P022 · Contextual comparison with protein structure prediction.** The abstract mentions AlphaFold while explaining how RNA conformers motivate a different prediction problem. The abstract supplies no evidence that the researchers used AlphaFold in their RNA conformer workflow. Evidence is in abstract. [Original article](https://doi.org/10.1038/s41586-024-07559-x)

**P157 · Discuss a possible future use of folding features.** The discussion cites two AlphaFold references when proposing that future pQTL work could integrate effects on folding. The authors do not report using AlphaFold in this study. The two cited titles contain the program name. The narrative discusses future work. Evidence is in citation context in paragraph 35. [Original article](https://doi.org/10.1038/s41588-024-01896-3)

**P017 · Predict structures for a catalogue of uncultivated taxa.** The authors explicitly report running ColabFold for their representative protein families. Both a results and a methods passage identify the service. The authors cite an AlphaFold database paper to support interpretation of prediction confidence. They do not name an AlphaFold backend or edition for their ColabFold runs. Evidence is in article paragraphs 15, 71, citation context in paragraph 71. [Original article](https://doi.org/10.1038/s41586-023-06955-z)

## Four direct ColabFold uses

The full XML census, including references and links, identified five papers mentioning ColabFold. Four identify its use. In the fifth, P052, the relevant passage cites the software paper for an AlphaFold2 model input.

**P017.** The authors used ColabFold to predict structures for representative proteins from their FESNov families. The article names ColabFold and reports incomplete predictions. It does not identify the wrapper version or a specific AlphaFold backend. See article paragraph 71. [Original article](https://doi.org/10.1038/s41586-023-06955-z)

**P026.** A comparative analysis in the paper explicitly used ColabFold v1.5.2. The paper separately attributes other predictions to AlphaFold2 and AlphaFold3. The ColabFold version applies to the comparative analysis. See article paragraph 53. [Original article](https://doi.org/10.1038/s41586-024-08493-8)

**P028.** The methods state that ColabFold provided the AlphaFold2 implementation used in the apoB100 structure analysis. The article identifies the backend generation. It reports no ColabFold release number and separately describes use of the AlphaFold3 server. See article paragraph 22. [Original article](https://doi.org/10.1038/s41586-024-08467-w)

**P232.** The authors specify ColabFold v1.5.5 with MMseqs2 for AlphaFold2 modeling involving JAG1 and for predicted template modeling scores. ColabFold is the cited workflow. MMseqs2 supplies sequence search and AlphaFold2 supplies the prediction model. See article paragraph 25. [Original article](https://doi.org/10.1016/j.ajhg.2024.06.011)

## Coverage and replay

The frozen cohort contains 250 distinct papers. The canonical AlphaFold name occurs in the catalog's body paragraphs for 20 papers, including five already reviewed separately. Searching abstracts, figure captions and tables identifies the additional observations above. Matching bibliography titles provide supporting locators only. The census does not inspect separate supplement files. Related names and AF2/AF3 abbreviations qualify an attribution only when the article identifies the software.

With the project's frozen XML cache, the command below verifies all 250 source fingerprints and independently regenerates the machine-readable review and this guide in memory. The default compares both artifacts to their saved bytes.

```sh
python tools/literature/alphafold_remaining_sources.py --xml-cache "$FROZEN_XML_CACHE"
```
