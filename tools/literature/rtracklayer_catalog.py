"""Reconcile rtracklayer and GenomicAlignments with the frozen 250-paper source corpus."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import interproscan_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from majiq_catalog import read, encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "998866942606c7812aa2e996179f90606d5eeb10"
DIR = "docs/literature/rtracklayer/"
REGISTRY, SOURCE, QUAL = [DIR+n+".json" for n in ("REGISTRY","SOURCE-ROLES","QUALIFICATION")]
ENTRY = "src/main/java/org/jlinalg/cli/RtracklayerCli.java"
NAMES = {"rtracklayer":"rtracklayer","genomicalignments":"GenomicAlignments"}
FUNCTIONS = {"rtracklayer":"BigWig signal import and chain-based coordinate conversion",
             "genomicalignments":"Counting imported signal intervals with summarizeOverlaps"}
ROLES = {
    ("P032","rtracklayer"):("1.62.0","Imported spike-in-scaled RNA polymerase II CTD BigWigs for pausing analysis and read scaled tracks for visualization with ggplot2.",
        "Qualified interval import and the track input to the pausing workflow. Smoothing, plots and upstream spike-in normalization are separate."),
    ("P094","rtracklayer"):("unreported","Converted regulatory and association coordinates to hg38 with liftOver. The authors’ White facial GWAS notebook retains one-result SNPs and left-joins by rsID.",
        "Checked original split, reverse and absent mappings, plus the notebook join on public White study SNPs. The exact package version, historical chain bytes and the authors’ filtered input tables are unreported or unavailable."),
    ("P032","genomicalignments"):("1.38.2","Counted imported BigWig intervals separately over TSS and gene-body features with summarizeOverlaps in IntersectionNotEmpty mode. The released function adds one to each count and divides each by its inclusive region width.",
        "Compared per-gene counts and pausing indices with the released function on a deposited Pol II CTD track. Donor averaging, expression selection and downstream tests remain separate.")
}
NOTE = "rtracklayer imports BigWig signal and lifts genomic intervals, retaining every result per query. GenomicAlignments counts overlapping intervals for the paper’s native Java pausing-index calculation."
ACTION = "Use the specified R editions. Check WARNINGS.md, zero or multiple mappings and repeated rsID joins. Interval counts and signal-weighted coverage answer different questions."


def totals():
    return dict(prior.totals(),named_labels=469,provider_definitions=508,observations=2787,
                reviewed_uses=2411,pending_uses=376,upstream=188,scoped_families=231,missing_labels=218)


def census(papers,cache):
    out={k:{} for k in NAMES}
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"],"Changed full text")
        xml=ET.fromstring(raw)
        require(any(e.text and e.text.lower()==paper["doi"].lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"),"DOI mismatch")
        for para in paragraphs(xml):
            for k,name in NAMES.items():
                m=re.search(r"(?<![A-Za-z0-9_])"+name+r"(?![A-Za-z_])",para["text"],re.I)
                if not m: continue
                pair=(paper["paper_id"],k)
                edition,usage,scope=ROLES[pair]
                r=out[k].setdefault(pair[0],dict(doi=paper["doi"],pmcid=paper["pmcid"],xml_sha256=paper["xml_sha256"],
                        edition=edition,use_summary=usage,scope=scope,paragraphs=[]))
                a=dict(section=para["section"],paragraph_index=para["paragraph_index"],matched_text=m[0],
                       paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest())
                r["paragraphs"].append(a)
                r.setdefault("primary",a)
    require({(k,p) for p,rs in out.items() for k in rs}==ROLES.keys(),"Unexpected reviewed source population")
    return dict(checked_papers=len(papers),tools=out)


def transition(cache):
    q=read(ROOT/QUAL)
    s=q["study"]
    require(q["full_import"]["total"]==s["full_track_records"] and q["full_import"]["all_coordinates_and_float32_scores_equal"],"Full BigWig comparison incomplete")
    require(s["pausing_genes"]==19276 and s["atlas_table_rows"]==10914 and s["regions_signal_rows"]>0 and
            s["max_relative_pausing_error"]<5e-14 and s["full_track_records"]>1000000,"Scientific evidence differs")
    require(q["control_map_counts"]==[2,0,1,1,0] and q["duplicate_join_rows"]==5 and
            q["exit_codes"]==dict(signal=0,pause=0,atlas=0,blocks=0,repeated=0,invalid=2,missing=3,**{"wrong-version":3}),"Controls differ")
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0),"Java validation differs")
    for path,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/path).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Changed source: "+path)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==6 and all(v["full_generation_readback"] and v["bytes"]>0 for v in refs.values()),"Reference readback incomplete")
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Stale catalog baseline")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    groups=[]
    for k,name in NAMES.items():
        roles=source["tools"][k]
        if k=="genomicalignments":
            require(all(t["id"]!=k for t in inventory+registry),"Package already present")
            pr=dict(id=k,name=name,pattern=r"(?<![A-Za-z0-9_])GenomicAlignments(?![A-Za-z0-9_])",role=FUNCTIONS[k])
            t={}
            registry.append(pr)
            inventory.append(t)
        else:
            pr=next(v for v in registry if v["id"]==k)
            t=next(v for v in inventory if v["id"]==k)
            require(t["implementation_status"]=="missing" and set(t["papers"])==roles.keys(),"Stale rtracklayer baseline")
        detail=" ".join(r["scope"] for r in roles.values())
        pr.update(existing_source=ENTRY,current_coverage="upstream-adapter-validated",coverage_note=detail)
        t.update(pr,implementation_status=pr["current_coverage"],implementation_source=ENTRY,implementation_scope=detail,
                 workflow_qualification=QUAL,source_role_qualification=SOURCE,papers=sorted(roles),paper_count=len(roles),
                 paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},validation_note="Original R execution and independent comparison with the authors’ released code.")
        groups.append((t,roles))
        for p in papers:
            if p["paper_id"] not in roles:continue
            r=roles[p["paper_id"]];a=r["primary"]
            u=next((t for t in p["tools"] if t["tool_id"]==k),None)
            if u is None:
                require(k=="genomicalignments","Unexpected missing use")
                u=dict(tool_id=k,tool=name,extraction_score=None,version_reported_near_name=r["edition"])
                p["tools"].append(u)
            shared=dict(analysis_role=FUNCTIONS[k],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                    evidence_paragraph_sha256=a["paragraph_sha256"],supporting_evidence=r["paragraphs"][1:],
                    source_role_qualification=dict(operation=FUNCTIONS[k],reported_edition=r["edition"],attribution="reviewed study methods and authors’ code"))
            u.update(shared,evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],
                     evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",usage_context="analysis-method-description",
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
            rev=next((x for x in ledger["reviews"] if (x["pmcid"],x["tool_id"])==(p["pmcid"],k)),None)
            if rev is None:
                rev=dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=k)
                ledger["reviews"].append(rev)
            rev.update(shared)
    n=sum(len(p["tools"]) for p in papers)
    statuses=Counter(x["implementation_status"] for x in inventory)
    summary.update(current_effective_registry=REGISTRY,rtracklayer_qualification=QUAL,distinct_named_tools=len(inventory),
                   paper_tool_observations=n,implementation_status_counts=dict(statuses),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=n-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=188,scoped=231,including_existing_adapters=231+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Catalog totals differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice=("rtracklayer and GenomicAlignments","250 papers · 231 validated tool families (43 native, 188 upstream) · 2,411 reviewed uses · 376 pending uses · 218 missing labels",
            NOTE,ACTION,"rtracklayer.md","rtracklayer-notice","interproscan-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    newline="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+newline for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache,"Writing the catalog requires all frozen full texts")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
