"""Audit pooled single-cell donor assignment methods in the frozen 250-paper cohort."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

NAMES={"vireo":"Vireo","souporcell":"souporcell","demuxlet":"demuxlet","freemuxlet":"freemuxlet","popscle":"popscle"}
PATTERNS={key:r"(?<!\w)"+(r"vireo(?:SNP)?" if key=="vireo" else key)+r"(?!\w)" for key in NAMES}
PAPERS={
    "vireo":{
        "P024":(41,None,"Matched genotypes to demultiplex pooled human brain nuclei after STARsolo alignment to hg38 and before aggregating per-library cell counts."),
        "P104":(29,"0.5.8","Matched genotypes with Vireo 0.5.8 after STARsolo hg38 alignment to assign nuclei from pooled brain libraries; Pegasus and Scanpy handled downstream processing.")},
    "souporcell":{
        "P008":(69,None,"Deconvolved genotypes in multiplexed developmental libraries and assigned cells to donors after ambient RNA correction. Scrublet handled a separate doublet screen."),
        "P032":(35,None,"Ran souporcell_pipeline.py for each well using BAMs, barcodes and reference FASTA. Used shared_samples.py on output VCFs to match donors across wells.")},
    "demuxlet":{
        "P187":(8,None,"Ran popscle demuxlet for each multiome well on barcodes with at least 1,000 RNA UMIs. Used GT, base quality 20, mapping quality 30, MAC 4 and call rate 0.95. Tested all 40 donors to identify sample swaps and retained the best-matched singlets."),
        "P192":(16,None,"Demultiplexed an eight-sample pool with donor genotypes and minimum mapping quality 30. Excluded doublets and ambiguous droplets. In a separate nuclei workflow, used imputed genotypes, retained best-matched singlets and followed with DoubletFinder.")},
    "freemuxlet":{
        "P073":(35,"v0.1-beta (popscle)","Used freemuxlet within the blood single-cell study’s preprocessing and doublet/donor demultiplexing workflow alongside DRAGEN and Cell Ranger. The methods identify the popscle v0.1-beta repository.")},
    "popscle":{
        "P073":(35,"v0.1-beta","Identified popscle v0.1-beta as the source of freemuxlet in blood single-cell preprocessing and donor demultiplexing."),
        "P187":(8,None,"Used the popscle implementation of demuxlet to find singlets and match against all 40 candidate donors per liver multiome well."),
        "P192":(16,None,"Used popscle demuxlet with donor genotypes for pooled droplets and imputed genotypes for nuclei, selecting best-matched singlets with minimum mapping quality 30.")}
}
SCOPE={"vireo":"Original Vireo 0.5.8 genotype matching is available on public and labeled controls. Study-specific pooled allele matrices, donor genotypes, genotype tags and resulting atlas assignments remain unverified.",
       "souporcell":"The separate souporcell BAM-to-cluster pipeline and cross-well donor comparison remain pending.",
       "demuxlet":"The popscle demuxlet likelihood workflow, paper-specific alignment filters and paper cohort donor calls remain pending.",
       "freemuxlet":"The popscle freemuxlet genotype-free workflow and original blood pool calls remain pending.",
       "popscle":"The population-scale suite's demuxlet and freemuxlet operations remain pending."}
def census(root,papers,cache):
    verify_fixed_cohort(root,root/"docs/literature/omics-2023-2026",papers)
    groups={key:{} for key in NAMES}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==p["xml_sha256"]
        tree=ET.fromstring(raw)
        assert p["doi"].lower() in [x.text.lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"]
        rows=paragraphs(tree)
        for key,pattern in PATTERNS.items():
            hits=[]
            for r in rows:
                match=re.search(pattern,r["match_text"],re.I)
                if match:
                    hits.append(dict(section=r["section"],paragraph_index=r["paragraph_index"],matched_text=match[0],
                                     paragraph_sha256=hashlib.sha256(r["text"].encode()).hexdigest()))
            if hits:
                ix,edition,use=PAPERS[key][p["paper_id"]]
                groups[key][p["paper_id"]]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],edition=edition,
                    primary=next(h for h in hits if h["paragraph_index"]==ix),paragraphs=hits,use_summary=use,scope=SCOPE[key])
    assert all(groups[k].keys()==PAPERS[k].keys() for k in groups)
    return dict(checked_papers=len(papers),roles=groups)
