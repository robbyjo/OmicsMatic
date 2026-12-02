"""Audit named Picard and hosted LiftoverVcf contexts across the frozen 250 papers."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

NAME=r"(?<![\w])Picard(?:[ -]?Tools)?(?![\w])"
COMMAND=r"\b(?:LiftoverVcf|MarkDuplicates(?:WithMateCigar|Spark)?|Collect(?:AlignmentSummary|InsertSize|RnaSeq|Wgs|Hs|Multiple|GcBias)Metrics|AddOrReplaceReadGroups|SamToFastq|EstimateLibraryComplexity|MergeBamAlignment|GatherBamFiles|MergeSamFiles|ReplaceSamHeader|FastqToSam|SortSam|CreateSequenceDictionary|BuildBamIndex|ReorderSam|DownsampleSam)\b"


def collect(cache):
    d=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((d/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,d,papers)
    labels=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    roles,hosted={},{}
    for p in papers:
        pid=p["paper_id"]
        xml=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(xml).hexdigest()==p["xml_sha256"],pid
        hits=[]
        for q in paragraphs(ET.fromstring(xml)):
            names=re.search(NAME,q["match_text"],re.I)
            commands=re.findall(COMMAND,q["match_text"],re.I)
            if not names and not commands:continue
            item=dict(paragraph_index=q["paragraph_index"],section=q["section"],matched_text=names.group() if names else commands[0],
                      commands=commands,paragraph_sha256=hashlib.sha256(q["text"].encode()).hexdigest())
            if names:hits.append(item)
            elif pid not in labels:
                hosted.setdefault(pid,[]).append(item)
        assert bool(hits)==(pid in labels),pid
        if not hits:continue
        old=next((x for x in p["tools"] if x["tool_id"]=="picard"),None)
        a=next(q for q in hits if q["paragraph_index"]==old["evidence_paragraph_index"]) if old else hits[0]
        if old:assert a["paragraph_sha256"]==old["evidence_paragraph_sha256"]
        roles[pid]=dict(labels[pid],pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=a,paragraphs=hits)
    assert roles.keys()==labels.keys()
    return dict(checked_papers=len(papers),named_papers=len(roles),named_paragraphs=sum(len(v["paragraphs"]) for v in roles.values()),papers=roles,
                command_only_in_other_papers=hosted)
