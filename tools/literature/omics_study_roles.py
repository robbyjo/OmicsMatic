"""Rebuild individually reviewed software uses and newly identified tools across the fixed paper collection."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import genetics_tool_roles as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from genetics_tool_roles import evidence
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "4f6f4e4d4396f347aa2a49cb3284e90667b6abf1"
DIR = "docs/literature/omics-study-roles/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
GUIDE = "literature/omics-study-roles/README.md"
NOTICE = "omics-study-roles-notice"

# Case-sensitive REViewer avoids ordinary references to a reviewer in published articles.
NEW = {
    "chiasig": ("ChiaSig", r"ChiaSig", {"P003": [88, 89]}),
    "peakachu": ("Peakachu", r"Peakachu", {"P003": [20, 87, 88, 89]}),
    "saintexpress": ("SAINTexpress", r"SAINT[\s-]*express", {"P032": [47]}),
    "artms": ("artMS", r"artMS", {"P032": [47]}),
    "expansionhunter-denovo": ("ExpansionHunter Denovo", r"(?:ExpansionHunter[\s-]*De\s*Novo|EHdn)", {"P179": [6]}),
    "reviewer-str": ("REViewer", r"(?-i:REViewer)", {"P179": [6, 7]}),
    "megahit": ("MEGAHIT", "MEGAHIT", {"P037":[34],"P054":[77]}),
    "maxbin2": ("MaxBin 2", "MaxBin\\s*2", {"P037":[34]}),
    "das-tool": ("DAS Tool", "DAS[ _]+Tool", {"P037":[34]}),
    "fasttree": ("FastTree", "FastTree(?:MP|2)?", {"P017":[43,47],"P026":[21],"P037":[64]}),
    "checkm": ("CheckM", "CheckM", {"P037":[37,63,64]}),
    "checkm2": ("CheckM2", "CheckM2", {"P054":[79,83,89]}),
    "bin-chicken": ("Bin Chicken", "Bin[ _-]Chicken", {"P054":[78]}),
    "ampliconarchitect": ("AmpliconArchitect", "AmpliconArchitect", {"P011":[19,20],"P042":[42]}),
    "promo-tf": ("PROMO", "(?-i:PROMO)", {"P089":[38]}),
    "ctcfbsdb": ("CTCFBSDB", "CTCFBSDB", {"P089":[38]}),
    "genomics-general": ("genomics_general", "genomics[_ -]general", {"P109":[34]}),
    "nucfreq": ("NucFreq", "NucFreq", {"P235":[4,15]}),
    "saffire": ("SafFire", "SafFire", {"P235":[4,5]}),
    "flagger": ("Flagger", "Flagger", {"P235":[4,15]}),
    "magpurify": ("MAGpurify", "MAGpurify", {"P037":[37]}),
    "alistat": ("Alistat", "Alistat", {"P017":[43]}),
    "ete3": ("ETE3", "ETE[ -]*3", {"P017":[47]}),
    "bakta": ("Bakta", "Bakta", {"P054":[79]}),
    "sylph": ("sylph", "sylph", {"P054":[21,24,84]}),
    "drep": ("dRep", "dRep", {"P037":[37],"P054":[79,84]}),
    "barrnap": ("barrnap", "barrnap", {"P054":[79]}),
    "graftm": ("GraftM", "GraftM", {"P054":[21,86,87,89]}),
    "padloc": ("PADLOC", "PADLOC", {"P026":[21,53]}),
    "washu-epigenome": ("WashU Epigenome Browser", "WashU (?:Epigenome|Genome) Browser", {"P003":[92],"P089":[38],"P126":[53]}),
    "ampliconclassifier": ("AmpliconClassifier", "AmpliconClassifier", {"P011":[20]}),
    "coverm": ("CoverM", "CoverM", {"P054":[79]}),
    "trnascan-se": ("tRNAscan-SE", "tRNAscan[–-]SE", {"P054":[79]}),
    "gistic": ("GISTIC", "GISTIC(?:2(?:\\.0)?)?", {"P042":[42],"P089":[4,32]}),
    "quast": ("QUAST", "QUAST", {"P037":[37]}),
}
TARGETED = r"(?<![A-Za-z0-9_])ExpansionHunter(?![A-Za-z0-9_]|[\s-]*De\s*Novo)"
MISSING = "A tested implementation of this paper's workflow remains pending."
REVIEW = {
    ("P003", "maps-contact"): ([89], None, "Chromatin loop calling from PLAC-seq",
        "MAPS called PLAC-seq loops at 10-kb resolution using default parameters. The authors combined "
        "those results with the 5-kb ChiaSig and Peakachu predictions."),
    ("P003", "chiasig"): ([88, 89], None, "Peak-associated chromatin interaction calling",
        "The authors ran ChiaSig across parameter settings on each ChIA-PET dataset and retained "
        "consistently detected loops. Those loops also supplied training examples for Peakachu. "
        "The two methods contributed a 5-kb loop set to the PLAC-seq analysis."),
    ("P003", "peakachu"): ([87, 88, 89, 20], None, "Supervised prediction of chromatin loops",
        "Peakachu learned chromatin contact patterns from GM12878 loops and predicted loops in H1 and HFFc6 "
        "Hi-C and Micro-C maps at 2, 5 and 10 kb. The ChIA-PET analysis trained chromosome-held-out models "
        "on ChiaSig loops at 2 and 5 kb, and the PLAC-seq analysis used 5-kb predictions."),
    ("P032", "saintexpress"): ([47, 46], "3.6.1", "Confidence scoring of protein interactions",
        "SAINTexpress scored candidate protein interactions using MaxQuant spectral counts and rabbit IgG "
        "pulldown controls. The study retained interactions with Bayesian false discovery rate at most 0.05."),
    ("P032", "msstats"): ([47], "4.8.7", "Label-free comparison of protein interactions",
        "The authors used MSstats within the artMS R package to quantify changes in protein interactions "
        "between resting and stimulated T cells by label-free mass spectrometry."),
    ("P032", "artms"): ([47], "1.18.0", "R workflow for quantitative proteomics",
        "The artMS package provided the study's interface to MSstats 4.8.7 for label-free comparison of "
        "protein interactions in resting and stimulated T cells."),
    ("P153", "sce2g"): ([49, 50, 15, 27, 62, 63], None, "Single-cell enhancer-to-gene prediction for GWAS",
        "The authors trained cell-type enhancer-to-gene models using accessibility, estimated contact and, "
        "for multiome data, accessibility–expression correlation. They benchmarked predictions from 28 "
        "cell types against 15,648 fine-mapped variants for 11 traits, then interpreted 17 traits using "
        "maps from 40 cell types."),
    ("P179", "expansionhunter"): ([6, 7], "5.0.0", "Genotyping known and newly identified repeat expansions",
        "ExpansionHunter tested known ataxia repeats. After the de novo search identified a ZFHX3 candidate, "
        "the authors added it to the targeted catalog, reran ExpansionHunter, and examined repeat structure "
        "in additional clinical and Swedish reference datasets."),
    ("P179", "expansionhunter-denovo"): ([6], "0.9.0", "Discovery of previously uncataloged repeat expansions",
        "ExpansionHunter Denovo screened for expansions outside the known disease loci. The authors "
        "intersected candidates with shared genomic segments and manually curated them, identifying "
        "the ZFHX3 trinucleotide repeat for targeted confirmation."),
    ("P179", "reviewer-str"): ([6, 7], "0.2.7", "Visualization of short tandem repeat reads",
        "The authors inspected REViewer graphics for the newly identified ZFHX3 expansion. They also used "
        "REViewer with ExpansionHunter to examine normal repeat structure across 300 in-house alleles and "
        "2,000 SweGen alleles."),
    ("P018", "cellprofiler"): ([99,96,135], None, "Image-based morphology measurements",
        "Custom CellProfiler pipelines measured microglial soma area, branch counts and skeleton length, and defined regions around parvalbumin cells to quantify perineuronal nets. The authors deposited the image-analysis pipelines with their study code."),
    ("P027", "isoquant"): ([26], "3.5.0", "Long-read splice isoform identification",
        "IsoQuant identified isoforms in mapped nanopore reads to characterize splice events in animal transcripts. The authors used an assembly input and retained the observed splice sites without splice correction."),
    ("P042", "delly"): ([42], "0.7.6", "Somatic structural variant calling in breast cancers",
        "DELLY called somatic structural variants from breast cancer genomes. The authors filtered the calls on tumor and normal read support, mapping quality and frequency in a panel of normals before manual review."),
    ("P044", "spectronaut"): ([47], "X", "Data-independent acquisition proteomics",
        "Spectronaut X analyzed DIA spectra from culture media, fetal liver and bone marrow plasma. Its embedded ID Picker algorithm performed protein inference. The study normalized the signals and quantified proteins from peptide fragment intensities. Results were filtered at 1% false discovery rate."),
    ("P053", "schicluster"): ([57,60], "1.3.2", "Single-cell chromatin contact imputation and loop calling",
        "scHiCluster imputed intrachromosomal contact matrices for individual neocortex cells. The authors used 100-kb, 25-kb and 10-kb matrices for compartments, boundaries and loops, respectively, and called loops in aggregated cell groups at 10 kb."),
    ("P089", "manta"): ([33], "1.4.0", "Somatic rearrangement calling in lymphoma",
        "Manta identified somatic rearrangements involving BCL2 and MYC. The authors filtered the calls with the defaults, inspected them in IGV and estimated allele frequencies from breakpoint-supporting reads and coverage."),
    ("P089", "proteinpaint"): ([38], None, "Mutation visualization",
        "ProteinPaint drew the study's lollipop mutation diagrams for the lymphoma analysis."),
    ("P094", "pycistopic"): ([36], "2.0a0", "Chromatin accessibility topic modeling",
        "pycisTopic modeled accessible chromatin in facial-development metacells and identified candidate enhancers. The authors binarized topics, annotated them by cell type and used the accessibility results in their SCENIC+ analysis."),
    ("P117", "numbat"): ([66], "2.6", "Allele- and expression-based single-cell clone assignment",
        "Numbat inferred somatic copy-number changes and assigned clonal identities in adrenal single-cell RNA-seq data. The authors visualized clones across UMAP coordinates and anatomical compartments."),
    ("P223", "ballgown"): ([10], None, "Short-read RNA-seq transcript workflow",
        "The authors named Ballgown in the HISAT2–StringTie–Ballgown workflow for short-read RNA-seq against GRCh38. They attributed read counts to Salmon and differential expression to edgeR. They did not specify a separate Ballgown test."),
    ("P230", "exome-germline-single-sample"): ([6], "3.0.4", "Germline variant processing for trio exomes",
        "The Broad WARP Exome Germline Single Sample pipeline processed hg38-aligned exome reads from probands and parents. The authors subsequently confirmed de novo HDAC3 variants by Sanger sequencing."),
    ("P002", "beast2"): ([39,38], "2.6.7", "Time-calibrated phylogeny of ancient genomes",
        "The authors compared strict and relaxed molecular clocks in BEAST 2 and estimated a time-calibrated phylogeny from 2,104 SNPs in ancient and comparative genomes."),
    ("P002", "treeannotator"): ([39], None, "Posterior tree summarization",
        "TreeAnnotator summarized the sampled phylogenies as the maximum clade credibility tree shown in Figure 4."),
    ("P006", "autodock"): ([81], "1.1.2", "Docking to a predicted host protein structure",
        "AutoDock Vina modeled lithocholic acid binding to the predicted structure of the human TULP3 protein. The authors visualized the docking result with PyMOL."),
    ("P037", "ggtree"): ([64], "3.2.1", "Visualization of a marker-gene phylogeny",
        "ggtree displayed the rooted marker-gene phylogeny comparing Prevotella copri metagenome-assembled genomes with cultured strains."),
    ("P037", "metabat2"): ([34], "2.12.1", "Binning stool metagenome assemblies",
        "MetaBAT2 and MaxBin2 independently binned contigs from participant-specific stool metagenome assemblies. The authors combined and dereplicated their bin sets with DAS Tool."),
    ("P045", "snpad"): ([38], None, "Diploid genotype calling in ancient human genomes",
        "snpAD called diploid genotypes by chromosome. The authors then filtered for mappability, depth and quality, merged the calls and annotated them with dbSNP."),
    ("P054", "singlem"): ([78,80,82,83], "1.0.0beta7 and 0.18.0", "Single-copy marker profiling and genome coverage assessment",
        "SingleM 1.0.0beta7 generated marker tables for choosing samples for binning. Version 0.18.0 profiled the shallow metagenomes and assessed what fraction of each community was represented by assembled genomes."),
    ("P054", "metabat2"): ([78], "2.12.1", "Binning environmental metagenome assemblies",
        "MetaBAT2 computed contig coverage from the selected samples' alignments and grouped assembly contigs into metagenome-assembled genomes."),
    ("P067", "deepstarr"): ([20], None, "Adaptation of a sequence prediction model architecture",
        "The Drosophila embryo study adapted the previously published DeepSTARR convolutional architecture to predict measured tissue-specific DNA accessibility. The article describes training an adapted model."),
    ("P068", "hifiadapterfilt"): ([46], None, "Screening long reads for residual adapters",
        "HiFiAdapterFilt identified residual adapter sequences in circular consensus reads. The authors excluded flagged reads before aligning sperm reads separately to the two haplotypes."),
    ("P079", "sprinter"): ([29,52], None, "Cell-cycle and clone inference from tumor single-cell DNA sequencing",
        "SPRINTER combined single-cell read counts and replication timing to infer copy-number clones and assign S- and G2-phase cells to them. The authors compared phase fractions across tumor clones."),
    ("P101", "blastkoala"): ([40], "2.2", "Functional annotation of millet genes",
        "BlastKOALA and KofamKOALA assigned KEGG annotations to population differentially expressed genes in broomcorn millet before pathway enrichment analysis."),
    ("P101", "kofamkoala"): ([40], None, "KEGG orthology annotation of millet genes",
        "The authors used KofamKOALA alongside BlastKOALA to annotate population differentially expressed genes for the millet pathway analysis. They tested enrichment with clusterProfiler."),
    ("P109", "selscan"): ([34], "2.0.0", "Cross-population haplotype selection analysis",
        "selscan calculated the cross-population extended haplotype homozygosity statistic to assess divergence among grape groups in the selection analysis."),
    ("P235", "yak"): ([4], "0.1", "Parental k-mer databases for trio phasing",
        "For three HGSVC trios, yak built paternal and maternal k-mer databases from parental short reads. hifiasm used the databases to phase contigs in the child's assembly."),
    ("P037", "megahit"): ([34], "1.1.4", "Assembly of gut metagenome contigs",
        "MEGAHIT assembled pooled shotgun reads separately for each of the 118 participants. The resulting contigs were quantified and binned into metagenome-assembled genomes."),
    ("P054", "megahit"): ([77], "1.2.9", "Assembly of environmental metagenome contigs",
        "MEGAHIT assembled trimmed reads from Danish shallow metagenomes. The study used 10,042 qualifying assemblies for genome recovery."),
    ("P037", "maxbin2"): ([34], "2.2.5", "Binning participant-specific metagenome assemblies",
        "MaxBin2 grouped assembled stool metagenome contigs into candidate genomes. DAS Tool reconciled these bins with the independent MetaBAT2 bins for each participant."),
    ("P037", "das-tool"): ([34], "1.1.2", "Combining metagenomic binning results",
        "DAS Tool merged and dereplicated the MaxBin2 and MetaBAT2 outputs separately for each participant in the childhood nutrition study."),
    ("P017", "fasttree"): ([43,47], "FastTree2 (patch unreported)", "Gene-family tree inference",
        "FastTree2 reconstructed gene-family phylogenies from aligned protein sequences and from back-translated codon alignments. The latter trees supported downstream gene-family selection analyses."),
    ("P026", "fasttree"): ([21], "2.1.11", "Protein phylogeny for comparison across bacterial groups",
        "FastTree estimated the protein tree shown in Extended Data Figure 1b from the chosen representative alignment. The authors used taxonomy annotations to interpret the branches."),
    ("P037", "fasttree"): ([64], "2.1.10", "Marker-gene tree inference",
        "FastTree reconstructed a phylogeny from aligned marker proteins in metagenome-assembled genomes and cultured isolates. The authors rooted and displayed the tree in R."),
    ("P037", "checkm"): ([37,63,64], "1.1.3", "Genome-bin quality assessment and marker extraction",
        "CheckM estimated completeness and contamination, supported refinement of assembled genome bins, and extracted conserved marker proteins for the comparison of Prevotella copri genomes and isolates."),
    ("P054", "checkm2"): ([79,83,89], "1.0.2", "Metagenome-assembled genome quality assessment",
        "CheckM2 estimated completeness and contamination of recovered genomes. The authors used these estimates to classify assembly quality, extend the SingleM reference and select genomes for comparative analysis."),
    ("P054", "bin-chicken"): ([78], "0.9.6", "Selecting samples for metagenomic binning",
        "Bin Chicken compared SingleM marker profiles across Danish metagenomes to select the ten most similar samples for multi-sample binning of each assembly."),
    ("P011", "ampliconarchitect"): ([20,19], None, "Use of published amplicon reconstructions",
        "The authors used Amplicon Repository reconstructions produced with AmpliconArchitect to compare TA-repeat overlap at breakpoint junctions in extrachromosomal and linear focal amplifications."),
    ("P042", "ampliconarchitect"): ([42], "1.2", "Reconstruction of cancer genome amplifications",
        "AmpliconArchitect detected and characterized extrachromosomal DNA amplicons in the breast cancer whole-genome study."),
    ("P089", "promo-tf"): ([38], "3.0.2", "Transcription factor motif analysis",
        "The lymphoma study used PROMO to analyze transcription factor binding motifs."),
    ("P089", "ctcfbsdb"): ([38], "2.0", "Prediction of potential CTCF binding sites",
        "The authors used CTCFBSDB to predict candidate CTCF binding sites in the sequences analyzed in the lymphoma study."),
    ("P109", "genomics-general"): ([34], None, "Population diversity and differentiation calculations",
        "The grapevine study used genomics_general alongside VCFtools to calculate nucleotide diversity and population differentiation for candidate regions under selection."),
    ("P235", "nucfreq"): ([4,15], None, "Detection of possible assembly errors",
        "NucFreq and Flagger assessed the contiguity and reliability of the MUC5AC and MUC5B region in phased human assemblies. The authors screened for collapses and misassemblies across the target region."),
    ("P235", "saffire"): ([4,5], None, "Inspection of human haplotype assembly alignments",
        "SafFire supported visual inspection of possible misalignments and regional contiguity around MUC5AC and MUC5B across the human haplotype assemblies."),
    ("P235", "flagger"): ([4,15], None, "Quality checks on haplotype-resolved assemblies",
        "Flagger helped assess regional assembly reliability and identify possible collapsed or misassembled sequence across the 160-kb mucin locus."),
    ("P037", "magpurify"): ([37], "2.1.2", "Refining metagenome-assembled genomes",
        "MAGpurify used the distribution of phylogenetic markers to refine genome bins after the initial completeness and contamination assessment."),
    ("P017", "alistat"): ([43], None, "Gene-family alignment summary statistics",
        "Alistat summarized each gene-family alignment, including mean sequence identity and the most divergent comparisons."),
    ("P017", "ete3"): ([47], None, "Phylogenetic workflow execution",
        "The authors used ETE3 to run their workflow for gene-family phylogenies. This produced trees used with codon alignments for downstream selection analyses."),
    ("P054", "bakta"): ([79], "1.8.1", "Functional annotation of assembled bacterial genomes",
        "Bakta annotated bacterial metagenome-assembled genomes using database version 5.0 and supplied rRNA and tRNA counts for assembly quality classification."),
    ("P054", "sylph"): ([84,21,24], "0.6.1", "Genome-level metagenomic abundance profiling",
        "sylph profiled Danish short-read metagenomes against the study's assembled genome catalog and supplied sample-by-genome abundance estimates."),
    ("P037", "drep"): ([37], "2.6.2", "Dereplicating participant metagenome assemblies",
        "dRep dereplicated the high-quality genome bins across participants following completeness and contamination checks."),
    ("P054", "drep"): ([79,84], "2.6.2", "Dereplicating environmental genome bins",
        "dRep clustered similar high- and medium-quality assembled genomes. The authors used cluster identifiers in their genome-level abundance catalog."),
    ("P054", "barrnap"): ([79], "0.9", "Archaeal ribosomal RNA annotation",
        "barrnap supplied rRNA counts from archaeal metagenome-assembled genomes for quality classification."),
    ("P054", "graftm"): ([86,21,87,89], "0.14", "Functional marker classification in environmental samples",
        "The authors used GraftM marker packages to classify nitrogen-cycle genes in Danish environmental metagenomes and interpret the distribution of nitrifying organisms."),
    ("P026", "padloc"): ([53,21], "1.1.0", "Annotation of defense systems in reference genomes",
        "The authors used PADLOC with database release 1.4.0 to identify Zorya annotations in a reference genome survey and summarize their phylogenetic distribution."),
    ("P089", "washu-epigenome"): ([38], "54.0.4", "Hi-C matrix visualization",
        "The authors visualized lymphoma Hi-C contact matrices in the WashU Epigenome Browser."),
    ("P126", "washu-epigenome"): ([53], None, "Chromatin-state visualization in diabetes locus interpretation",
        "The authors used the WashU Epigenome Browser to view published chromatin-state annotations lifted to GRCh38 when interpreting diabetes-associated variants."),
    ("P011", "ampliconclassifier"): ([20], None, "Use of previously classified focal amplifications",
        "The authors used published Amplicon Repository data incorporating AmpliconClassifier classifications to compare breakpoint contexts of extrachromosomal DNA and other focal amplifications."),
    ("P054", "coverm"): ([79], "0.6.1", "Coverage estimation for assembled genomes",
        "CoverM calculated mean coverage of dereplicated metagenome-assembled genomes in the Danish environmental atlas."),
    ("P054", "trnascan-se"): ([79], "2.0.9", "Archaeal transfer RNA annotation",
        "tRNAscan-SE supplied tRNA counts from archaeal metagenome-assembled genomes. The authors used RNA gene counts alongside completeness and contamination estimates for quality classification."),
    ("P042", "gistic"): ([42], "2.0.23", "Recurrent somatic copy-number aberrations",
        "GISTIC identified recurrently amplified or deleted regions in breast cancer genomes after copy-number segmentation."),
    ("P089", "gistic"): ([32,4], "2.0", "Significant focal copy-number changes",
        "The authors used GISTIC to find significant focal copy-number changes in lymphoma from exonic CNVkit calls. CNVkit used matched nontumor DNA where available and a generic neutral reference otherwise."),
    ("P037", "quast"): ([37], "4.5", "Assembly quality summary statistics",
        "QUAST provided assembly summary statistics for reconstructed stool microbial genomes. The authors aggregated them with CheckM measurements for their supplementary results."),
}
PRIMARY = {
    ("P003", 87): "749703c873ebddc4504aa468b63cd61dfd9314ee851f0bb1b3761dd387182982",
    ("P003", 88): "a19139f8d5bdb2831fd443cb2e5d38ea7c57860e79ed45f02260bea22b18f781",
    ("P003", 89): "f6b3e026bbd2a4cd12c8e136effb8def3c040dcef1b3964a83c91f58734c2cc7",
    ("P032", 47): "c611ed663da6512cd72637c8ddd52040d20f48ad6291a46c56efb2593c2402a0",
    ("P153", 49): "7d8bbdfd28812553e78fd0e6eaa85d3dd2259cc2755e84ee375132c1928644b6",
    ("P179", 6): "43273148312e36212d86e8e20f9c12dbe157ef5428a857043652289c1d86f4a4",
    ("P018", 99): "c8ba8753905c19440101a8cb22ee673c6c53c3803bbe361370c37e8c0e6cdc58",
    ("P027", 26): "ed514e2c7b7d1473eeafa7b3b16d5a38f9b2fd496d6333a29bbb724f80144ceb",
    ("P042", 42): "8c8107a4b7b62968a75304f09da16c03e6f74777a6e966e557786a2bbbafc7e6",
    ("P044", 47): "2a881fc1d7c36f5c1a4cfb0cf749d5065c999c76fb83cd3c9b11d752c86f7648",
    ("P053", 57): "59beea0eb807663987c5366b80d6d3b852d7b1521e627a10b07d97239eec111a",
    ("P089", 33): "cce11b0f4b57963f6011b752c2ec9c70ccafa6350315a17f343381845a35379a",
    ("P089", 38): "08358f96726de9538e3090a1930de2e7f8cde49a900d080a918a5dbc06e159d8",
    ("P094", 36): "675a8af666d1a78db1e76333c052aa2ad316fa17f8978b8d9c332f4f628d71f6",
    ("P117", 66): "469cd1a97abd41b5ca3f94ed4c335c4b7d919a8b4432607e95fadc9b4986f5f7",
    ("P223", 10): "4c5b5a51658efb96cabd0943ccfec2ce8e97b73de281161bc3befafcfa197df1",
    ("P230", 6): "4bdf42ed1adc6e24f8cce433da5bd86871c566b2b4d9854ad14eff235bcc235f",
    ("P002", 39): "4c1e10540c75eec5484df906554a26ced2f38d6da311ae14a51d81832aa95bbf",
    ("P006", 81): "4e11620a1e7568f7d76c1d9146ce12528b7adabbb40c4a1a229b8c006eb42a63",
    ("P037", 64): "9109e94921274f3da8570cded4521b02d1982c45807225f8da4143df44cabda1",
    ("P037", 34): "9c74aa41a30897fde688e0148db475a7d4241169fcd2ca2501dff3dc4c52d400",
    ("P045", 38): "a130ec425519a650acdc03c1638620849129433e42e1b9e23befc2a39795a3e0",
    ("P054", 78): "85fd4c76eea40fc30953e5f625d7bb431abf94462ebe1d4c3dc8b1d4a98c2aa5",
    ("P067", 20): "65da242d859e936210bfe7ff49ec6f6d44438a96ad7cbcebb8b93c98c87f28b8",
    ("P068", 46): "f5c96442b2c51af2089eddb46e486420cc4d29e3e309dee0e17a2b97e3e4d8f7",
    ("P079", 29): "72f445e15cfa9d5ee716355ce32a125b3c4be19bb80f9c120efb2f12858d98c0",
    ("P101", 40): "d4a8574e9cb30d87c993a41916bd33966ce218ac691428df8cb329653b8061f3",
    ("P109", 34): "40639162b1a37293a510566a5bfa3b26be5dd612f8b8bd6eb4f2416c973f9062",
    ("P235", 4): "65fd96ce40de72bb72b41fffa2caab799aa30131c5f3c547093d3355b0e8a263",
    ("P054", 77): "3eab353430392b5025c340a0b9daf96c42a781315117305469be54b36e9108b0",
    ("P017", 43): "1707f1790600864512fb5bda1008a525d8bb71c687a58fa45a46a0804701fc46",
    ("P026", 21): "b585244201614b31272a60d70be72f58d59393e57c58812f55554bcda06d7e2e",
    ("P037", 37): "cd2254ab2c83e11956a25803b87cb569726dd70f2e2f7d91e644e68aa4f384c4",
    ("P054", 79): "a98fb44027c90fa563859ba0366a8b92645a33316a862d68a928a0300cb0037a",
    ("P011", 20): "34e2efe947f1256317528a1dc3cd40d4d9798403b6d4e6117cb3118e822c5adb",
    ("P017", 47): "075349fe4e1970baebb9c15fa1a106fc34640c776d700b0c03e36f56d9544b76",
    ("P054", 84): "ae3b625a9fb5036e98ea063dfe6eda9d54210b8d53f9ef4c6f75bd071ee65671",
    ("P054", 86): "9ded1fc33129bc60b1b988418c9d69561b2e80507bd304c0fce141b5a76d089f",
    ("P026", 53): "01c61918d887b2cd5f147dedf9a4ac0130bce39e8cacf4619e504859e69eb4ec",
    ("P126", 53): "022aa74694cb13459981f21d615186fd88efdf424e675e43e9dc73fac1897563",
    ("P089", 32): "1aa92379b3ebcd47466c65fd2609dbe2a13be19519c6640b58e6e855661d0a8f",
}


def totals():
    new_uses = sum(key in NEW for _, key in REVIEW)
    c = prior.totals()
    return dict(c, named_labels=c["named_labels"] + len(NEW), provider_definitions=c["provider_definitions"] + len(NEW),
                observations=c["observations"] + new_uses, reviewed_uses=c["reviewed_uses"] + len(REVIEW),
                pending_uses=c["pending_uses"] - len(REVIEW) + new_uses, missing_labels=c["missing_labels"] + len(NEW))


def scan(papers, tools, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    census = {k: {} for k in [*NEW, "expansionhunter"]}
    reviewed = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Full text differs for " + pid)
        body = {r["paragraph_index"]: r for r in paragraphs(ET.fromstring(raw))}
        for key, hits in census.items():
            paragraphs_hit = [i for i, r in body.items() if re.search(tools[key]["pattern"], r["match_text"], re.I)]
            if paragraphs_hit:
                hits[pid] = paragraphs_hit
        for (study, key), (indices, version, role, usage) in REVIEW.items():
            if study != pid:
                continue
            row = body[indices[0]]
            anchor = evidence(row)
            name = re.search(tools[key]["pattern"], row["match_text"], re.I)
            require(name and anchor["paragraph_sha256"] == PRIMARY[pid, indices[0]], "Primary source changed for " + key)
            anchor["matched_text"] = name.group()
            reviewed.setdefault(key, {})[pid] = dict(primary=anchor, supporting=[evidence(body[i]) for i in indices[1:]],
                role=role, use_summary=usage, version_reported=version, pmcid=paper["pmcid"],
                doi=paper["doi"], xml_sha256=paper["xml_sha256"])
    for key, (_, _, expected) in NEW.items():
        require(census[key] == expected, "Review additional occurrences of " + key)
    require(census["expansionhunter"] == {"P179": [6, 7, 28, 46]}, "Review targeted ExpansionHunter contexts")
    return reviewed, census


def guide(groups):
    rows = ["# Software roles in human genetics, proteomics and comparative omics", "",
            f"The {len(REVIEW)} records identify each program's contribution to its study. All 250 full texts were checked "
            f"for the {len(NEW)} newly cataloged names. [Source evidence](SOURCE-ROLES.json)", "",
            "| Paper | Tool | Version reported | How the authors used it |", "|---|---|---|---|"]
    for tool, roles in groups:
        for pid, r in roles.items():
            rows.append(f"| [{pid}](https://doi.org/{r['doi']}) | {tool['name']} | "
                        f"{r['version_reported'] or 'Unreported'} | {r['use_summary']} |")
    rows += ["", "P011 reused published Amplicon Repository results. P003 obtained deposited ChIP-seq tracks from the WashU data portal. "
             "P044 used the ID Picker algorithm embedded in Spectronaut. [Provenance distinctions](SOURCE-ROLES.json)", "", "## Implementation status", "",
             "These study workflows await implementation or qualification. P153 supplies fine-mapped GWAS benchmarks "
             "for scE2G. P032 supplies public mass spectrometry results for proteomics validation. For P179, discovery "
             "with ExpansionHunter Denovo, targeted genotyping with ExpansionHunter and visualization with REViewer "
             "require separate comparisons. [Implementation inventory](../omics-2023-2026/implementation-plan.md)", ""]
    return "\n".join(rows).encode()


def transition(cache):
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, prior.REGISTRY, HANDOVER]}
    fields = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*fields, prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Preceding catalog differs")
    inventory = {t["id"]: t for t in tools}
    definitions = {t["id"]: t for t in registry}
    for entry in [definitions["expansionhunter"], inventory["expansionhunter"]]:
        entry["pattern"] = TARGETED
    for key, (name, expression, members) in NEW.items():
        require(key not in definitions and key not in inventory, "Software already cataloged: " + key)
        software_papers = [pid for pid, tid in REVIEW if tid == key]
        role = REVIEW[software_papers[0], key][2]
        definition = dict(id=key, name=name, pattern=r"(?<![A-Za-z0-9_])(?:" + expression + r")(?![A-Za-z0-9_])",
                          role=role, current_coverage="missing", existing_source=None, coverage_note=MISSING)
        item = dict(definition, paper_count=len(software_papers), papers=software_papers, implementation_status="missing",
                    implementation_source=None, implementation_scope=MISSING, validation_note=MISSING)
        inventory[key] = item
        registry.append(definition)
        tools.append(item)
    reviewed, census = scan(papers, inventory, cache)
    old_reviews = {(r["pmcid"], r["tool_id"]) for r in ledger["reviews"]}
    by_paper = {p["paper_id"]: p for p in papers}
    groups = []
    for key, roles in reviewed.items():
        t = inventory[key]
        groups.append((t, roles))
        for pid, r in roles.items():
            paper = by_paper[pid]
            anchor = r["primary"]
            found = [o for o in paper["tools"] if o["tool_id"] == key]
            require(len(found) == (0 if key in NEW else 1) and (paper["pmcid"], key) not in old_reviews,
                    "Unexpected existing paper or review credit for " + pid + "/" + key)
            if found:
                obs = found[0]
            else:
                obs = dict(tool_id=key, tool=t["name"], usage_context="analysis-method-description",
                           evidence_source_kind="primary-jats")
                paper["tools"].append(obs)
            attributes = dict(analysis_role=r["role"], use_summary=r["use_summary"],
                implementation_scope_note=t["implementation_scope"], matched_text=anchor["matched_text"],
                evidence_paragraph_index=anchor["paragraph_index"], evidence_paragraph_sha256=anchor["paragraph_sha256"],
                evidence_section=anchor["section"], evidence_locator=paper["fulltext_url"] + " (section: " + anchor["section"] + ")",
                source_role_qualification=dict(record=SOURCE, attribution=(
                    "reuse of published Amplicon Repository outputs" if pid == "P011" and key in {"ampliconarchitect", "ampliconclassifier"}
                    else "individually reviewed primary study")))
            obs.update(attributes, review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                       evidence_selection="individually-reviewed-paragraph", version_reported_near_name=r["version_reported"])
            ledger["reviews"].append(dict(pmcid=paper["pmcid"], doi=paper["doi"], tool_id=key,
                                          version_reported=r["version_reported"], **attributes))
        sources = t.setdefault("additional_source_role_records", [])
        if SOURCE not in sources:
            sources.append(SOURCE)
    counts = totals()
    summary.update(distinct_named_tools=len(tools), current_effective_registry=REGISTRY,
                   paper_tool_observations=counts["observations"], reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=counts["pending_uses"], omics_study_role_qualification=SOURCE,
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)))
    require(validate(papers, tools, summary, ledger, registry) == counts, "Final catalog arithmetic differs")
    after = {n: encode(v) for n, v in zip([*fields, REGISTRY], [papers, tools, summary, ledger, registry])}
    after[SOURCE] = encode(dict(frozen_full_texts=len(papers), named_paragraph_indices=census, roles=reviewed,
        source_distinctions={
            "P003/WashU Epigenome Browser": {"paragraph": 92, "role": "Downloaded deposited ChIP-seq tracks from the data portal. Software execution was not reported."},
            "P044/ID Picker": {"paragraph": 47, "role": "The protein inference algorithm was integrated into Spectronaut."},
            "P230/WARP": {"paragraph": 6, "role": "WARP is the distribution of the cataloged Exome Germline Single Sample workflow."}}))
    after[DIR + "README.md"] = guide(groups)
    metrics = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
               f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
               f"{counts['observations']:,} paper–tool uses reviewed · {counts['pending_uses']} pending · "
               f"{counts['missing_labels']} missing labels")
    notice = ("Software roles across the 250-paper catalog", metrics,
              f"{len(REVIEW)} uses were checked against primary methods, including {len(NEW)} newly identified tools.",
              "All presently inventoried paper–tool observations have an individual source review. Paper-wide discovery and missing implementations remain open.", GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice,
                                      guide_label="Paper roles and reported versions"))
    heading, census_text, remaining = before[HANDOVER].decode().split("\n\n", 2)
    old = prior.totals()
    for old_text, new_text in [(f"{old['observations']:,} paper", f"{counts['observations']:,} paper"),
                               (f"{old['reviewed_uses']:,} have", f"{counts['reviewed_uses']:,} have"),
                               (f"{old['pending_uses']} await review", f"{counts['pending_uses']} await review"),
                               (f"{old['named_labels']} named tools", f"{counts['named_labels']} named tools"),
                               (f"{old['missing_labels']} missing labels", f"{counts['missing_labels']} missing labels"),
                               (prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))]:
        require(old_text in census_text, "Unexpected previous handover: " + old_text)
        census_text = census_text.replace(old_text, new_text)
    msg = ("The P153 scE2G GWAS benchmark and P032 MSstats analysis now have reviewed descriptions. "
           "Their tested integrations remain priorities. All currently inventoried observations have a source review. "
           "Further paper-wide and supplementary tool discovery is open. [Methods, versions and implementation status](omics-study-roles/README.md)")
    reviewed_sentence = f"Of {counts['observations']:,} paper–tool observations, {counts['reviewed_uses']:,} have individually reviewed sources and 0 await review."
    require(counts["pending_uses"] == 0 and reviewed_sentence in census_text, "Unexpected review census")
    census_text = census_text.replace(reviewed_sentence, f"All {counts['observations']:,} cataloged paper–tool observations have individually reviewed sources.")
    remaining = remaining.replace("Among the 30 uses awaiting source review, prioritize P153 scE2G for its public fine-mapped GWAS benchmark and P032 MSstats for its public proteomics measurements.", "Prioritize implementation of P153 scE2G and P032 MSstats using their public benchmarks.")
    after[HANDOVER] = (heading + "\n\n" + census_text + "\n\n" + msg + "\n\n" + remaining).encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    if args.apply:
        (ROOT / DIR).mkdir(parents=True, exist_ok=True)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
