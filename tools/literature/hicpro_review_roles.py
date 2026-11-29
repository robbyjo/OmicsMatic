# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Four individually audited named primary contexts; original extracted versions stay unchanged."""
ROLES={
 'P122':dict(paragraphs=[58],reported_version='3.1.0',
  usage='Processed Capture Micro-C reads with reported HiC-Pro 3.1.0 and Bowtie2 2.4.4 against a human genome. The reported preprocessing trims reads to 50 bases and normally pools two biological replicates, with stated single-replicate exceptions. Valid contacts were subsequently selected for regions of interest and converted to maps with Cooler 0.9.1.',
  caution='The named context does not establish the human assembly or a complete executed HiC-Pro configuration. Capture Micro-C as an assay name does not establish use of the HiC-Pro CAPTURE_TARGET branch. Trimming, replicate pooling, region selection and Cooler map construction remain separate; do not infer those choices from the current standalone runtime.',
  operations=['HiC-Pro valid-contact processing of Capture Micro-C reads','reported Bowtie2 alignment within the processing chain'],
  separate=['reported FastQC and Trim Galore/Cutadapt preprocessing','read cropping to 50 bases and biological-replicate pooling exceptions','post-HiC-Pro region-of-interest contact selection','Cooler 0.9.1 matrix construction']),
 'P155':dict(paragraphs=[44],reported_version=None,
  usage='Processed Hi-ChIP data with HiC-Pro against the mouse mm10 reference and the reported restriction-fragment reference, then used Hichipper downstream. The reported HiC-Pro workflow removes duplicates, selects valid interactions and builds binned contact maps with default settings. Its HiC-Pro edition is unreported.',
  caution='Default settings without a software edition do not establish the current 3.1.0 profile or a complete original command. Hichipper processing and the author reference/fragment preparation are separate. Do not silently assign an edition, digestion recipe, bin grid or historical configuration.',
  operations=['Hi-ChIP duplicate removal and valid-contact identification','binned contact-map construction'],
  separate=['mm10 and reported restriction-fragment reference preparation','downstream Hichipper analysis']),
 'P228':dict(paragraphs=[9],reported_version='3.1.0',
  usage='Reports HiC-Pro 3.1.0 within nf-core/hic 2.1.0 for Arima Hi-C processing against GRCh38, with an Arima digestion setting, HiCExplorer TAD caller and minimum mapping quality 10. The paragraph also reports Bowtie2 alignment settings. Cooler maps, ICE, HiCExplorer, differential-contact analysis and later TAD/compartment interpretation form a broader workflow.',
  caution='The reported standalone edition and nf-core/hic attribution do not establish that the unmodified standalone 3.1.0 source was executed: embedded-source correspondence remains unresolved. Preserve the original paragraph and its en-dash spelling in the reported alignment flag; do not silently repair it into an executed author command. Cooler resolutions, HiCExplorer/ICE, diffHic/edgeR models and TAD/compartment work remain separate.',
  operations=['reported HiC-Pro contact processing within nf-core/hic 2.1.0','reported Arima/GRCh38 and mapping-quality settings'],
  separate=['nf-core pipeline orchestration and unresolved embedded-source lineage','reported Bowtie2 settings and original flag spelling','Cooler maps and normalization','HiCExplorer TADs, diffHic/edgeR and compartment interpretation']),
 'P248':dict(paragraphs=[47],reported_version=None,
  usage='Used HiC-Pro to identify valid Hi-C interactions and filter invalid contacts for the cucumber CG88 data. HiCExplorer subsequently generated contact heat maps at 150 kb resolution. The HiC-Pro edition is unreported.',
  caution='The plant dataset does not establish a human reference, a specific original HiC-Pro edition, a digestion/configuration recipe or a complete author command. The 150 kb heat-map resolution belongs to the reported HiCExplorer step; do not silently assign it as the entire HiC-Pro bin grid.',
  operations=['valid Hi-C interaction identification','invalid-contact filtering'],
  separate=['CG88 input and author reference preparation','HiCExplorer 150 kb heat-map generation'])
}
