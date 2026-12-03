"""Reconcile FACSDiva export analysis with the previously reviewed 17 paper roles."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import bcl_fastq_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "b974c378e54f18ac8e1430d00cad4a931056e275"
DIR = "docs/literature/facsdiva/"
REGISTRY, QUAL, SOURCE = (DIR+x+".json" for x in ("REGISTRY","QUALIFICATION","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/FacsDivaCli.java"
GUIDE = "docs/facsdiva.md"
NOTE = ("Native Java reads saved FACSDiva tube populations and replays a selected hierarchy of linear scatter gates from FCS. "
        "The optional CytoML operation recomputes the complete supported tube gate tree and reports discrepancies with saved counts.")
ACTION = ("Confirm the scatter height/width convention and inspect the saved and recomputed gate counts. "
          "Cytometer acquisition and sorting require the original instrument. The 17 paper methods retain their individual attributions.")


def totals():
    return dict(prior.totals(), native=45, scoped_families=234, missing_labels=215)


def census(papers, old, cache):
    found = {}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"], "Changed frozen full text")
        xml=ET.fromstring(raw)
        require(p["doi"].lower() in [e.text.lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"], "DOI differs")
        anchors=[]
        for row in paragraphs(xml):
            m=re.search(r"(?<![a-z])facs[\s-]*diva(?![a-z])",row["text"],re.I)
            if m:
                anchors.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid=p["paper_id"]
        legacy=old[pid]
        use=next(u for u in p["tools"] if u["tool_id"]=="facsdiva")
        first=next(a for a in anchors if a["paragraph_sha256"]==use["evidence_paragraph_sha256"])
        found[pid]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=p["xml_sha256"],primary=first,paragraphs=anchors,
                        edition=legacy["reported_version"],role=legacy["role_kind"],use_summary=legacy["use_summary"],scope=legacy["remaining_scope"])
    require(found.keys()==old.keys() and len(found)==17, "FACSDiva paper population changed")
    return dict(checked_papers=len(papers),named_papers=len(found),named_paragraphs=sum(len(r["paragraphs"]) for r in found.values()),papers=found)


def transition(cache=None):
    q=read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=3,failures=0,errors=0,skipped=0) and q["saved_gate_rows"]==58 and q["tube_count"]==13
            and q["saved_counts_and_percentages_equal"],"Saved export qualification differs")
    for mode,expected in [("recorded",[19090,17870,17511,12315,1155,1099]),("swapped",[19090,10886,3738,3414,534,522])]:
        v=q["profiles"][mode]
        require(v["replay_counts"]==expected and v["native_scatter_counts"]==expected[1:3] and
                v["all_replay_memberships_equal_direct"] and v["native_scatter_memberships_equal_direct"],"Event comparison failed: "+mode)
    require(q["negative_controls"]=={"unknown-tube":2,"missing-r":3,"missing-package":3,"fluorescence":2,"wrong-fcs":2},"Failure controls differ")
    for path,digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/path).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Changed source "+path)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==4 and all(r["full_generation_readback"] and r["crc32c"] and r["generation"] for r in refs.values()),"Missing reference recovery")
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    tool=next(t for t in inventory if t["id"]=="facsdiva")
    provider=next(t for t in registry if t["id"]=="facsdiva")
    require(tool["implementation_status"]=="missing","Unexpected prior status")
    source=census(papers,tool["paper_role_qualification"],cache) if cache else read(ROOT/SOURCE)
    roles=source["papers"]
    current_profiles=["exported-tube-counts","native-linear-scatter","cytoml-tube-replay"]
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles: continue
        u=next(t for t in paper["tools"] if t["tool_id"]=="facsdiva")
        r=next(t for t in ledger["reviews"] if t["tool_id"]=="facsdiva" and t["pmcid"]==paper["pmcid"])
        for row in [u,r]:
            require(row["evidence_paragraph_sha256"]==roles[pid]["primary"]["paragraph_sha256"],"Changed source anchor")
            row["implementation_scope_note"]=roles[pid]["scope"]+" The offline profiles apply to exported data. Original study execution remains unverified."
            row["source_role_qualification"]["available_profiles"]=current_profiles
        tool["paper_role_qualification"][pid]["available_profiles"]=current_profiles
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                native_component_available=True,public_CLI_available=True,global_CLI_dispatch_available=True,source_build_required=True,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0,
                current_documentation=GUIDE,current_qualification=QUAL,source_role_qualification=SOURCE,
                validation_note="58 saved population rows. Native scatter and optional CytoML replay checked event by event; vendor differences reported.",
                current_paper_role_limits=ACTION)
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,facsdiva_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=45,scoped=234,including_existing_adapters=234+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice=("FACSDiva saved populations and event replay",
            "250 papers · 234 validated tool families (45 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 215 missing labels",
            NOTE,ACTION,"facsdiva.md","facsdiva-notice","bcl-fastq-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,[(tool,roles)],None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"): sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    nl="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+nl for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path)
    p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires frozen full text")
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
