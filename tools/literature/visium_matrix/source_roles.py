"""Audit named spatial software and its study-specific methods in the frozen paper cohort."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

ROOT=Path(__file__).resolve().parents[3]
BASE="743b0bd1f597cd32caa53fafed41a43724af1aee"
# The optional Loupe Browser suffix also matches the abbreviated name in P005.
# The Loupe file mentioned alongside LoupeR is a format, and is adjudicated below.
TOOLS={
    "spaceranger":("Space Ranger",r"(?<!\w)Space[-\s]*Ranger(?!\w)","Spatial transcriptomics read processing"),
    "loupe-browser":("Loupe Browser",r"(?<!\w)Loupe(?:\s*Browser)?(?!\w)","Interactive spatial spot selection and image alignment"),
    "louper":("LoupeR",r"(?<!\w)LoupeR(?!\w)","Export of single-cell analysis to Loupe format"),
    "visiumstitcher":("VisiumStitcher",r"(?<!\w)VisiumStitcher(?!\w)","Multi-section Visium image and spot registration"),
    "bayesspace":("BayesSpace",r"(?<!\w)BayesSpace(?!\w)","Spatial clustering and subspot expression enhancement"),
    "bin2cell":("bin2cell",r"(?<!\w)bin2cell(?!\w)","Cell reconstruction from Visium HD bins"),
    "stardist":("StarDist",r"(?<!\w)StarDist(?!\w)","Nucleus and cell segmentation from microscopy images"),
}
# Each tuple specifies the primary paragraph, edition, operation, paper use and remaining scope.
ROLES={
"spaceranger":{
"P005":(60,"1.3.0","Mouse spinal-cord Visium processing","Processed manually annotated tissue spots and aligned mouse spinal-cord reads against mm10-2020-A. Loupe supplied the initial spot annotation.","The native matrix workflow consumes the existing spot calls. The original read alignment and anatomical registration remain unverified."),
"P008":(91,"2.0.0","Capture-area image registration and tissue detection","Aligned the Visium barcode grid to each human H&E capture image and classified spots as tissue or background. The resulting abundance matrix went to Squidpy.","Native filtering uses completed position calls. Image registration and tissue classification require the original runtime."),
"P051":(122,"1.3.0 (mouse); 3.1.1 (human HD)","Mouse Visium counting and human Visium HD registration","Generated a filtered mm10 expression matrix for mouse samples with 1.3.0. For human lung HD data, supplied GRCh38-2020-A, the human v2 probe set, Loupe registration JSON, H&E and CytAssist images to count 3.1.1.","Classic RNA count-matrix processing is supported. Original read processing, manual registration and HD bin counting remain open."),
"P070":(34,"1.1.0","Embryonic limb Visium alignment and quantification","Processed sample FASTQs and histology with the GRCh38-3.0.0 reference and the reported internal STAR 2.5.1b. Spot positions from three capture areas were later transformed and stitched.","The native command preserves each capture area's coordinates. Cross-section transforms and read alignment are separate operations."),
"P085":(31,"1.2.1","Human and mouse cortex expression counting","Selected on-tissue spots from fluorescence images in Loupe, then used count for read alignment, expression quantification and preliminary clustering against GRCh38 and mm10.","Counts and tissue calls can be consumed directly. The original clustering, species-specific alignments and subsequent cluster-based exclusions remain open."),
"P094":(30,None,"Facial-development Visium processing","The article attributes Visium read processing to Space Ranger. It used normalized raw counts for GWAS enrichment and restricted denoised counts to neighborhood graphs and spot clustering.","The linked mapping script invokes Cell Ranger count. Its flags cannot establish a Space Ranger command or edition. The original processing remains unresolved."),
"P096":(52,"1.3.0","Cortical Visium fiducial detection and UMI counting","Used Loupe's alignment wizard with H&E images, then aligned FASTQs against GRCh38, detected tissue and fiducials, and counted barcodes and UMIs with count. Matrices fed cell2location and BayesSpace.","Native output filtering and count summaries are available. Original fiducial detection, read mapping and subspot prediction require distinct comparisons."),
"P100":(42,"3.1.1","Liver spatial-expression preprocessing","Processed spatial libraries with the stated default settings and the 10x GRCh38 reference. The paper assigned the single-cell libraries to Celescope.","The paper omits a full Space Ranger command and assay settings. Native CSV positions and MEX require a completed compatible count run."),
"P117":(49,"2.0.0 (human); 3.0.1 (mouse HD)","Human adrenal Visium and mouse adrenal Visium HD","Processed human Visium data with GRCh38-2020-A and 2.0.0. Mouse HD data used 3.0.1, mm10-2020-A and mouse v2 probes before bin2cell assigned 2-µm bins to cells.","The classic matrix workflow applies to compatible human outputs. HD bin assignment, cell segmentation and the original pipelines remain open."),
"P165":(54,"3.0.1 (reported); 2.1.0 (deposited MEX)","Mouse FFPE gene counts and per-spot QC","Reported mapping mouse Visium reads against mm10 using 3.0.1. Kept spots with at least 500 counts and 200 detected features before Seurat analysis. Loupe supplied biopsy spot assignments.","All 32 deposited MEX files identify 2.1.0. SITSC11 HDF5 confirms it. Native filtering was compared on that sample; the producing runtime and the paper's attribution remain distinct."),
},
"loupe-browser":{
"P005":(60,None,"Manual spinal-cord spot annotation","Used Loupe to annotate spots lying on tissue before Space Ranger processing.","Manual anatomical annotations and the original application remain pending."),
"P051":(122,None,"Tissue masking and HD image registration","Removed off-tissue spots before mouse mapping and manually selected human lung HD areas. Passed the exported registration JSON to Space Ranger 3.1.1.","An existing tissue mask can be consumed; creating or editing Loupe registration files remains pending."),
"P085":(31,None,"Fluorescence-guided tissue spot selection","Used the Loupe image alignment tool to identify Visium spots intersecting tissue in fluorescence images.","The interactive fluorescence annotation remains pending."),
"P096":(52,"4.0","Visium Manual Alignment Wizard","Used the Loupe 4.0 wizard on H&E images before cortical Visium counting.","The historical desktop wizard remains pending."),
"P165":(54,None,"Biopsy-specific spot export","Extracted spot barcodes assigned to each 2-mm biopsy for pseudo-bulk comparison with the DNA samples.","The original biopsy selections and GUI export remain pending."),
},
"louper":{"P087":(56,"1.1.4","Loupe file creation","Generated a Loupe-format file using LoupeR 1.1.4 alongside a separate ShinyCell application.","LoupeR export remains pending. File creation does not establish a Loupe Browser run.")},
"visiumstitcher":{"P070":(2,None,"Affine stitching of three hindlimb capture areas","Aligned the peripheral capture areas to the central image, applied exported affine transforms to spot positions, kept spots in overlapping regions and assembled one AnnData object.","The authors linked separate image- and RNA-stitching notebooks. Native within-slide coordinates do not reproduce those transforms.")},
"bayesspace":{
"P021":(105,None,"Spatially clustered module visualization","Averaged each module's spot-level PC1 score over nine BayesSpace-defined spatial clusters for visualization.","The cluster label use is documented. This paragraph does not specify who fit the clustering model."),
"P085":(35,None,"Joint spatial clustering of cortical samples","Offset coordinates across slides, ran spatialPreprocess, applied Harmony by sample and selected nine human and fifteen mouse clusters after comparing anatomy.","The joint clustering and anatomical selection remain pending."),
"P096":(54,"1.5.1","Subspot expression regression","Used regression to project higher-resolution principal components into gene expression. The model used seven PCs, eight clusters, 100,000 iterations and a 10,000-iteration burn-in.","The historical subspot model and gene-level comparisons remain pending."),
},
"bin2cell":{
"P051":(123,"0.3.2","Visium HD bin-to-cell reconstruction","Filtered HD bins, destriped the matrix, segmented H&E and smoothed expression images with StarDist, expanded labels and combined bins into cells.","The segmentation models, secondary labels and cell aggregation remain pending."),
"P117":(51,"0.3.0","Mouse adrenal HD bin assignment","Assigned 2-µm bins to cells with bin2cell and StarDist, summed constituent transcript counts and averaged their coordinates.","Cell-level aggregation and original segmentation remain pending."),
},
"stardist":{
"P010":(78,None,"Custom three-dimensional nuclei segmentation","Trained a StarDist 3D model on manually labelled composite images, then predicted segmentations for each field of view.","Training inputs, fitted weights and image-level predictions remain pending."),
"P051":(123,None,"HD and multiplex-image nuclear segmentation","Invoked H&E and fluorescence StarDist models through bin2cell with 0.1 probability and NMS thresholds. A separate ImageJ plugin segmented DAPI in multiplexed imaging.","The bin2cell edition and StarDist model names do not establish a StarDist package version. Both image workflows remain pending."),
"P117":(51,None,"Nuclear segmentation within bin2cell","Used bin2cell 0.3.0 as a wrapper around StarDist for adrenal HD bin-to-cell assignments.","The underlying StarDist edition and model are unspecified."),
"P158":(30,None,"Nuclear classification in confocal images","Used an in-house machine-learning procedure based on StarDist to classify detected nuclei in the dentate gyrus before intensity thresholding.","The in-house classifier and training material remain pending."),
}}


def collect(cache):
    folder=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((folder/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,folder,papers)
    out={k:{} for k in TOOLS}
    excluded=[]
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==p["xml_sha256"]
        ps=paragraphs(ET.fromstring(raw));pid=p["paper_id"]
        for key,(_,pattern,_) in TOOLS.items():
            hits=[]
            for para in ps:
                match=re.search(pattern,para["match_text"],re.I)
                # The two descriptive methods paragraphs explicitly share the named subsection.
                section_hit=key=="visiumstitcher" and re.search(pattern,para["section"],re.I)
                if match or section_hit:
                    entry=dict(section=para["section"],paragraph_index=para["paragraph_index"],matched_text=(match or section_hit).group(),
                               paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest())
                    if not match:entry["name_location"]="section title"
                    if key=="loupe-browser" and pid=="P087":
                        excluded.append(dict(paper=pid,reason="Loupe output file; conversion attributed to LoupeR",evidence=entry));continue
                    hits.append(entry)
            assert bool(hits)==(pid in ROLES[key]),(key,pid)
            if not hits:continue
            ix,edition,role,use,scope=ROLES[key][pid]
            out[key][pid]=dict(edition=edition,role=role,use_summary=use,scope=scope,pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],
                               primary=next(a for a in hits if a["paragraph_index"]==ix),paragraphs=hits)
    return {k:dict(checked_papers=len(papers),named_papers=len(v),papers=v,excluded=excluded if k=="loupe-browser" else []) for k,v in out.items()}
