"""Audit every BWA-meth name or original citation in the 250 fixed paper XMLs."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"(?<![a-z0-9])bwa[-_ ]?meth(?:\.py)?(?![a-z0-9])",re.I)
CITE=re.compile(r"bwa[-_ ]?meth|1401\.1129|Fast and accurate alignment of .*bisulfite",re.I)
PAPER="https://doi.org/10.1016/j.ajhg.2025.12.004"
PIPE="https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/bf4280b304215de76843e9d646c92d1e1fa6d106/"
USES=[("MutPred2",6,"Applied","Missense effect prediction."),("VEST4",6,"Applied","Missense effect prediction."),
      ("BayesDel",6,"Applied","Missense effect prediction."),("Image Studio",13,"Applied","Western blot protein quantification."),
      ("MethylDackel",19,"Applied","Extracted methylation calls from marked alignments. Paragraph 20 also attributes DMR methylation rates to these outputs."),
      ("metilene",19,"Applied","Identified case–control differentially methylated regions."),
      ("Seaborn",20,"Applied","Produced hierarchical clustering and heatmap with clustermap."),
      ("GeneMatcher",4,"Recruitment service","Recruited additional comparable individuals."),
      ("gnomAD",5,"Population reference","Used release 4 for population allele frequencies."),
      ("ClinVar",43,"Deposition","Submitted identified KDM2A variants.")]
RULES=[("Trim Galore","Snakefile#L57","Clipped eight bases from both ends of both paired reads and invoked FastQC."),
       ("SAMtools","Snakefile#L72","Converted and sorted alignments and indexed the marked BAM in line 91."),
       ("mosdepth","Snakefile#L113","Calculated target coverage."),
       ("Snakemake","README.md","Managed workflow dependencies and isolated environments."),
       ("BWA","envs/nf.yaml","Pinned BWA 0.7.17 engine used by the BWA-meth wrapper.")]

def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    historical_ids={"SAMtools":"samtools","mosdepth":"mosdepth","Snakemake":"snakemake","BWA":"bwa"}
    hashes,roles={},{}
    for p in papers:
        key=p["paper_id"];blob=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        hashes[key]=hashlib.sha256(blob).hexdigest();assert hashes[key]==p["xml_sha256"]
        doc=ET.fromstring(blob);pars=list(paragraphs(doc))
        matches=[x for x in pars if NAME.search(x["text"])]
        cites=[x.get("id") for x in doc.findall(".//ref-list/ref") if CITE.search(" ".join(x.itertext()))]
        if not matches and not cites:continue
        assert key=="P174" and [x["paragraph_index"] for x in matches]==[19] and not cites
        row=matches[0];others=[]
        for tool,index,kind,use in USES:
            pp=next(q for q in pars if q["paragraph_index"]==index);assert tool in pp["text"]
            others.append(dict(tool=tool,source_role=kind,previous_catalog_id=None,section=pp["section"],index=index,use=use,
                               sha256=hashlib.sha256(pp["text"].encode()).hexdigest(),source=PAPER))
        for tool,pointer,use in RULES:
            others.append(dict(tool=tool,source_role="Transitive engine" if tool=="BWA" else "Cited workflow only",
                               previous_catalog_id=historical_ids.get(tool),section=pointer,use=use,source=PIPE+pointer))
        roles[key]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=hashes[key],section=row["section"],index=19,
                        sha256=hashlib.sha256(row["text"].encode()).hexdigest(),role="Aligned trimmed peripheral-blood enzymatic methyl-seq reads to GRCh38.",companion_intake=others)
    assert len(hashes)==250 and set(roles)=={"P174"}
    return dict(status="PASS",articles=len(hashes),direct_applications=["P174"],source_roles=roles,
                reviewed_companion_baseline="The original 2,990 paper–tool observations before this P174 expansion.",
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest())

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n")
