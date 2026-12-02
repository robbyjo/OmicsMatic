"""Audit the named HaploReg and bcl2fastq2 contexts in the fixed 250-paper cohort."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

BASE="cb16ded9840f07adfa3ddca2814c01acb06b73d4"
PATTERNS={"haploreg":r"(?<!\w)Haplo[- ]?Reg(?!\w)","bcl2fastq":r"(?<!\w)bcl[-_ ]?2[-_ ]?fastq(?:2)?(?!\w)"}
HAP={
    "P073":("Splicing-QTL chromatin annotation",None,
            "Used HaploReg to examine the regulatory chromatin at rs6751481 and rs74258942. Reported a blood-associated promoter and enhancer, respectively.",
            "The release and epigenome query settings are unspecified. The v4.2 comparison resolves individual epigenomes and both chromatin models. The paper's fine-mapping and LD estimates are separate evidence."),
    "P169":("Distance to candidate genes","4.1",
            "Obtained gene distances from HaploReg 4.1 for the colorectal cancer effector-gene prioritization.",
            "The tested service is 4.2. A 4.1 distance table, the original query list, and the gene annotation choice are needed to reproduce the reported distances."),
    "P192":("Linkage disequilibrium between two variants","4.2",
            "Reported HaploReg 4.2 r² of zero for rs10494217 and rs4659153. The study separately reported r² of 0.03 in its Finnish METSIM cohort.",
            "The article does not give the HaploReg population. In the EUR control the variants are 304,605 bp apart on hg38 and the source returned no pair. The command leaves its r² missing."),
}
NEW={
    "P005":("Mouse transcriptome library demultiplexing","2.17 in one workflow",
            "Used Bcl2fastq2 2.17 to demultiplex a NovaSeq S2 run. A separate NovaSeq X Plus workflow named Bcl2fastq2 without an edition.",
            "Keep the two instrument descriptions and edition attribution distinct. No licensed converter was executed."),
    "P054":("Environmental library demultiplexing","2.20.0",
            "Demultiplexed Illumina libraries with bcl2fastq2 2.20.0 before processing the resulting reads with fastp.",
            "The run folder, sample sheet and licensed execution environment are unavailable for this review."),
}
BCL_ROLES={"P032":"CUT&RUN FASTQ generation","P037":"Pooled library demultiplexing","P050":"Sequencing library demultiplexing",
           "P051":"Sample FASTQ production","P056":"NovaSeq base-call conversion","P063":"Initial sequence processing",
           "P065":"Read demultiplexing","P099":"Barcode mismatch handling","P169":"MPRA library conversion","P228":"Index mismatch handling"}


def collect(cache):
    name="docs/literature/omics-2023-2026/papers.json"
    papers=json.loads(subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT))
    verify_fixed_cohort(ROOT,(ROOT/name).parent,papers)
    out={k:{} for k in PATTERNS}
    for p in papers:
        pid=p["paper_id"]
        data=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(data).hexdigest()==p["xml_sha256"],pid
        paragraphs_found=paragraphs(ET.fromstring(data))
        for key,pattern in PATTERNS.items():
            found=[]
            for q in paragraphs_found:
                hit=re.search(pattern,q["match_text"],re.I)
                if hit:found.append(dict(section=q["section"],paragraph_index=q["paragraph_index"],matched_text=hit.group(),
                                         paragraph_sha256=hashlib.sha256(q["text"].encode()).hexdigest()))
            expected=set(HAP) if key=="haploreg" else set(NEW)|set(BCL_ROLES)
            assert bool(found)==(pid in expected),(key,pid)
            if not found:continue
            old=next((x for x in p["tools"] if x["tool_id"]==key),None)
            if key=="haploreg":role,edition,use,scope=HAP[pid]
            elif pid in NEW:role,edition,use,scope=NEW[pid]
            else:role,edition,use,scope=BCL_ROLES[pid],old["version_reported_near_name"],old["use_summary"],old["implementation_scope_note"]
            a=next(q for q in found if q["paragraph_index"]==old["evidence_paragraph_index"]) if old else found[0]
            if old:assert a["paragraph_sha256"]==old["evidence_paragraph_sha256"]
            out[key][pid]=dict(role=role,edition=edition,use_summary=use,scope=scope,pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=a,paragraphs=found)
    return {k:dict(checked_papers=len(papers),named_papers=len(v),named_paragraphs=sum(len(r["paragraphs"]) for r in v.values()),papers=v) for k,v in out.items()}
