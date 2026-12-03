"""Verify all frozen article bodies and distinguish software mentions from sequencing terminology."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET
from collect_omics_review import paragraphs

SUITE="subread-suite"
COUNTER="featurecounts"
PATTERNS={SUITE:r"(?<![A-Za-z])subread(?![A-Za-z])",COUNTER:r"(?<![A-Za-z])feature[\s-]*counts(?![A-Za-z])"}
EXCLUSIONS={SUITE:{"P013":"R package attribution","P037":"PacBio read terminology","P214":"PacBio read terminology"},
            COUNTER:{"P082":"Protein feature totals","P123":"QC feature totals","P133":"Chromatin feature totals"}}
# The suite name is an attribution for a particular operation.
ROLES={
    "P032":("2.0.1","RNA-seq gene counting","Used featureCounts from Subread 2.0.1 to count deduplicated alignments against GENCODE v41 basic.",
            "Gene counting on supplied alignments is supported. Original UMI deduplication is upstream of this command."),
    "P050":("2.0.1","Counting software attribution","Attributed gene-level sequencing counts to featureCounts in the Subread distribution.",
            "This record identifies the software distribution. It confers no additional family credit."),
    "P124":("1.4.6-p4 (RNA); 1.4.6 (ATAC)","Gene and peak counting","Used featureCounts 1.4.6-p4 for RNA gene counts against GENCODE v22 comprehensive. The separate ATAC section reports 1.4.6 for counting reads in peaks.",
            "The RNA and peak-count operations take supplied features and alignments. The article gives different version strings in the two sections. Their original command lines and study-wide counts remain unverified."),
    "P182":("2.0.3","Cartilage RNA-seq gene counting","Counted STAR alignments at the gene level with featureCounts from Subread 2.0.3. Separately, the study aggregated RSEM estimates. The released filtering notebook identifies RSEM expected counts as its input.",
            "The original featureCounts edition was checked with human RNA-seq alignments. RSEM estimates, cohort QC and preprocessing remain distinct. The public code share contains downstream notebooks."),
    "P228":("1.5.2","Unique exonic gene-hit counting","Summarized uniquely mapped exonic reads to gene_id with Subread featureCounts 1.5.2. The released report describes strand-aware counting for strand-specific libraries. Eight deposited single-sample hit tables can be compared with the combined raw counts and two DESeq2 input matrices.",
            "The original binary was tested for read and fragment units. Native merging uses all eight published hit tables. Original study BAMs, strand settings and the exact counting invocation were unavailable in the deposit.")
}

ADDITIONAL_COUNTS={
    "P049":("1.5.1","RNA-seq gene-overlap counting","Counted alignments overlapping annotated mouse gene loci with featureCounts 1.5.1 before differential expression analysis.","The original edition operates on supplied alignments and annotation. The original BAMs and complete study flags were unavailable."),
    "P089":("2.0.0","RNA-seq gene quantification","The software methods name featureCounts 2.0.0 for measuring gene expression after STAR alignment.","The release is supported for supplied-alignment gene counting. The software list gives no complete counting command."),
    "P227":("2.0.0","Human blood exonic read counting and sample QC","Counted exonic reads at gene level with featureCounts 2.0.0. The study reports 60,617 genes and 4,778 samples and used assigned read depth during sample QC.","The released executable was compared on two public human RNA-seq alignments. The complete blood cohort and its downstream sample QC were outside that comparison.")
}

def census(papers,cache):
    matches={k:{} for k in PATTERNS}
    assert len(papers)==250
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==paper["xml_sha256"]
        root=ET.fromstring(raw)
        dois=[x.text.lower() for x in root.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"]
        assert paper["doi"].lower() in dois
        for row in paragraphs(root):
            for tool,pattern in PATTERNS.items():
                match=re.search(pattern,row["text"],re.I)
                if not match:continue
                pid=paper["paper_id"]
                matches[tool].setdefault(pid,[]).append(dict(paragraph_index=row["paragraph_index"],section=row["section"],
                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(),matched_text=match[0]))
    for tool in PATTERNS:
        assert EXCLUSIONS[tool].keys()<=matches[tool].keys()
    suite=set(matches[SUITE])-EXCLUSIONS[SUITE].keys()
    counter=set(matches[COUNTER])-EXCLUSIONS[COUNTER].keys()
    prior={p["paper_id"] for p in papers if any(t["tool_id"]==COUNTER for t in p["tools"])}
    assert suite==ROLES.keys() and counter==prior|{"P228"}
    return dict(checked_papers=250,patterns=PATTERNS,matches=matches,excluded=EXCLUSIONS,
                confirmed_papers={SUITE:sorted(suite),COUNTER:sorted(counter)})

def roles(capture,papers,tool):
    by_id={p["paper_id"]:p for p in papers}
    selected=ROLES if tool==SUITE else ("P032","P049","P089","P124","P182","P227","P228")
    output={}
    for pid in selected:
        edition,role,use,scope=(ROLES if pid in ROLES else ADDITIONAL_COUNTS)[pid]
        paper=by_id[pid]
        anchors=capture["matches"][tool][pid]
        output[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],role=role,edition=edition,
                         use_summary=use,scope=scope,primary=anchors[0],paragraphs=anchors)
    return dict(checked_papers=250,named_papers=len(capture["confirmed_papers"][tool]),papers=output,
                census="docs/literature/subread/CENSUS.json",study_evidence="docs/literature/subread/QUALIFICATION.json")
