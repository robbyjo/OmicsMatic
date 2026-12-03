"""Publish source-reviewed MAJIQ, MAJIQTL and MAJIQ-CAT roles against the frozen 250-paper cohort."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import locityper_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs, tool_matches
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS = prior.ROOT,prior.META,prior.DATA,prior.SUMS
read,encode = prior.read,prior.encode
BASE = "91817f33114842ee06ba29223a0c0a1136e6192b"
DIR = "docs/literature/majiq/"
QUAL,REGISTRY,SOURCE = [DIR+s+".json" for s in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/MajiqCli.java"
NOTE = "Licensed MAJIQ V3 builds splice graphs and quantifies per-sample PSI. Java extracts retained-intron identifiers and PSI following the Geuvadis study script. MAJIQTL and the MAJIQ-CAT portal have separate pending records."
ACTION = "Supply a registered private runtime, annotation and sample sheet. Preserve PSI coverage batch membership. PSI stages run with one thread after parallel upstream runs produced incomplete sample columns. Read WARNINGS.md."
TITLES = {"majiq":"MAJIQ","majiqtl":"MAJIQTL","majiq-cat":"MAJIQ-CAT"}
PATTERNS = {"majiq":r"(?<![A-Za-z0-9_])MAJIQ(?![A-Za-z0-9_]|[- ]CAT\b)",
            "majiqtl":r"(?<![A-Za-z0-9_])MAJIQTL(?![A-Za-z0-9_])",
            "majiq-cat":r"(?<![A-Za-z0-9_])MAJIQ[- ]CAT(?![A-Za-z0-9_])"}
STUDIES = {
    ("P181","majiq"):(23,"3","Retained-intron quantification in Geuvadis","The authors ran MAJIQ v3 with intron retention enabled, quantified sample PSI and compared retained-intron phenotypes with RNA phenotypes by Spearman correlation.","The released command sequence and native extraction were tested on public human RNA-seq data. Repeating the 34,752-intron Geuvadis analysis and downstream associations remains open."),
    ("P190","majiq"):(32,None,"Local splicing variation phenotypes for sQTL mapping","The authors used MAJIQ local splicing variation measurements to represent junction use in their sQTL analysis and integrated this information with isoform ratios.","The qualified v3 profile produces a local splicing PSI table. The edition and exact study configurations require additional evidence."),
    ("P190","majiqtl"):(36,None,"Splicing QTL discovery and effect estimation","MAJIQTL integrated splicing and isoform-ratio phenotypes, weighted multiple tests for sGene discovery and modeled variant effects. This is a distinct downstream tool.","The complete MAJIQTL association and effect-estimation workflow is pending."),
    ("P223","majiq-cat"):(15,None,"Tissue representation of neurological gene splicing","The authors used the MAJIQ-CAT portal to compare splicing of 2,484 expressed neurological genes in clinically accessible and clinically relevant tissues.","The historical gene list and portal export require separate validation. An automated request for each grouped TSV returned an HTML challenge page.")
}


def totals():
    return dict(prior.totals(),named_labels=468,provider_definitions=507,observations=2786,scoped_families=225,
                upstream=183,reviewed_uses=2399,pending_uses=387,missing_labels=223)


def census(papers,cache):
    roles={key:{} for key in TITLES}
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"],"Full text changed")
        xml=ET.fromstring(raw)
        require(paper["doi"].lower() in [(e.text or "").lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"],"DOI changed")
        rows=paragraphs(xml)
        for key,name in TITLES.items():
            anchors=[]
            for row in rows:
                match=re.search(PATTERNS[key],row.get("match_text",row["text"]),re.I)
                # Some older JATS paragraphs include inline citation numbers adjoining the tool name in visible text.
                if not match:
                    pat=PATTERNS[key].replace("(?![A-Za-z0-9_]", "(?![A-Za-z_]")
                    match=re.search(pat,row["text"],re.I)
                if match:
                    anchors.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=match[0],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
            if not anchors:
                continue
            pid=paper["paper_id"]
            ix,edition,role,use,scope=STUDIES[pid,key]
            anchor=next(a for a in anchors if a["paragraph_index"]==ix)
            value=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],edition=edition,role=role,
                       use_summary=use,scope=scope,primary=anchor,paragraphs=anchors)
            if key=="majiqtl":
                candidate,=tool_matches([r for r in rows if r["paragraph_index"]==ix],
                    [dict(id=key,name=name,pattern=PATTERNS[key],role=role)],{key:anchor["paragraph_sha256"]})
                value["intake"]={k:v for k,v in candidate.items() if k not in ("evidence_text","evidence_sentence")}
            roles[key][pid]=value
    require({(pid,key) for key,group in roles.items() for pid in group}==STUDIES.keys(),"Unexpected MAJIQ population")
    return dict(checked_papers=len(papers),roles=roles)


def transition(cache=None):
    q=read(ROOT/QUAL)
    require(q["comparison"]["native_public"]["author_table_equal"] and q["comparison"]["native_SRSF4"]["author_table_equal"],"Intron reference failed")
    require(q["comparison"]["raw"]["raw_psi_mean"]==dict(compared=5428,missing=1165,different=0),"PSI comparison differs")
    require(q["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0) and q["controls"]=={"missing_runtime":3,"missing_license":3,"invalid_input":2},"Runtime controls differ")
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==2 and all(r["full_generation_readback"] and r["generation"] and r["crc32c"] for r in refs.values()),"Reference recovery failed")
    for filename,sha in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/filename).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Qualification source changed: "+filename)
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Prior totals changed")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    groups=source["roles"]
    old=next(t for t in inventory if t["id"]=="majiq")
    require(old["implementation_status"]=="missing" and old["papers"]==["P181","P190","P223"],"MAJIQ prior records changed")
    render=[]
    for key,name in TITLES.items():
        group=groups[key]
        for pid,r in group.items():
            paper=next(p for p in papers if p["paper_id"]==pid)
            anchor=r["primary"]
            if key=="majiqtl":
                row=dict(r["intake"])
                row.update(evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+paper["pmcid"]+"/ (section: "+anchor["section"]+")")
                paper["tools"].append(row)
            else:
                row=next(t for t in paper["tools"] if t["tool_id"]=="majiq")
                require(row["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Existing source anchor differs")
            review=dict(tool_id=key,doi=paper["doi"],pmcid=paper["pmcid"])
            require(not any(t["tool_id"]==key and t["pmcid"]==paper["pmcid"] for t in ledger["reviews"]),"Review already exists")
            ledger["reviews"].append(review)
            row.update(tool_id=key,tool=name,matched_text=anchor["matched_text"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
            for record in (row,review):
                record.update(analysis_role=r["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                              evidence_paragraph_sha256=anchor["paragraph_sha256"],supporting_evidence=[a for a in r["paragraphs"] if a!=anchor],
                              source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed primary paper source"))
            paper["tools"].sort(key=lambda t:t["tool_id"])
        status="upstream-adapter-validated" if key=="majiq" else "missing"
        scope=NOTE if key=="majiq" else next(iter(group.values()))["scope"]
        info=dict(id=key,name=name,pattern=PATTERNS[key],role=old["role"] if key=="majiq" else next(iter(group.values()))["role"],
                  current_coverage=status,existing_source=ENTRY if key=="majiq" else None,coverage_note=scope)
        tool=dict(info,paper_count=len(group),papers=sorted(group),implementation_status=status,implementation_source=info["existing_source"],
                  implementation_scope=scope,validation_note=scope,source_role_qualification=SOURCE)
        if key=="majiq":
            tool["workflow_qualification"]=QUAL
            registry[registry.index(next(t for t in registry if t["id"]==key))]=info
            inventory[inventory.index(old)]=tool
        else:
            require(all(t["id"]!=key for t in registry),"Provider already present")
            registry.append(info);inventory.append(tool)
        render.append((tool,group))
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,majiq_qualification=QUAL,distinct_named_tools=len(inventory),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=387,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(upstream=183,scoped=225,including_existing_adapters=225+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated populations differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    # The P223 record previously used the generic label; P190 retains that label and gains its downstream tool.
    views=dict(before)
    sections=re.split(r"(?m)(?=^## P\d{3}:)",before[META[5]].decode())
    pos=next(i for i,text in enumerate(sections) if text.startswith("## P223:"))
    sections[pos],n=re.subn(r"(?m)^\| MAJIQ \|","| MAJIQ-CAT |",sections[pos]);require(n==1,"P223 display row changed")
    views[META[5]]="".join(sections).encode()
    notice=("MAJIQ splicing quantification and retained-intron extraction",
            "250 papers · 225 validated tool families (42 native, 183 upstream) · 2,399 reviewed uses · 387 pending uses · 223 missing labels",
            NOTE,ACTION,"majiq.md","majiq-notice","locityper-notice")
    after.update(publish_review_views(views,META,papers,inventory,summary,render,None,notice))
    sums=checksums(before[SUMS])
    for n,content in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(content).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache,"Publishing requires frozen paper XML")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
