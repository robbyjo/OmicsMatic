"""Publish one executed rMATS workflow and one compatibility citation."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import easyqc_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "e2e79c305c6b052052a862ce7d5caddd55b0192f"
DIR = "docs/literature/rmats/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/RmatsFitCli.java"
GUIDE = "rmats-fit.md"
NOTE = "Original rMATS-Turbo 4.1.2 BAM counting and independent-group fits for five alternative-splicing event types, with native Java selection for JC and JCEC result sets."
ACTION = "Check used reads for each BAM and keep JC and JCEC counts separate. Review NA rows, use the declared biological group order, and preserve the paper's strict raw P and inclusive absolute delta PSI thresholds."
PAPERS = {
    "P027": (55,"4.1.2","Used rMATS 4.1.2 after STAR alignment of C. elegans reads to quantify alternative splicing events. Selected events with absolute delta PSI at least 0.05 and raw P below 0.05.",
             "Exact post-fit selection on all ten GSE288885 deposited tables. Original fitting was independently qualified on a separate human alignment panel. The original worm reads and alignments have not been refit."),
    "P190": (42,None,"Discussed rMATS as an example of event-based splicing quantification and described compatibility with MAJIQTL. The study does not establish that the authors ran rMATS.",
             "Compatibility citation only. No rMATS execution or model result is attributed to this study.")
}

def totals():
    return dict(prior.totals(), reviewed_uses=2497,pending_uses=298,scoped_families=243,upstream=197,missing_labels=210)


def census(papers,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    groups={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full-text checksum differs")
        tree=ET.fromstring(raw)
        require(any((x.text or "").lower()==p["doi"].lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"),"DOI differs")
        anchors=[]
        for row in paragraphs(tree):
            m=re.search(r"\brmats(?:-turbo)?\b",row["match_text"],re.I)
            if not m:continue
            pid=p["paper_id"]
            anchor=dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            anchors.append(anchor)
        if anchors:
            pid=p["paper_id"]
            index,version,use,scope=PAPERS[pid]
            expected=[55] if pid=="P027" else [2,42,62]
            require([a["paragraph_index"] for a in anchors]==expected,"rMATS contexts changed for "+pid)
            groups[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],
                             primary=next(a for a in anchors if a["paragraph_index"]==index),
                             paragraphs=anchors,use_summary=use,scope=scope,version=version,
                             study_execution=pid=="P027")
    require(groups.keys()==PAPERS.keys(),"rMATS study census differs")
    return dict(checked_papers=len(papers),roles={"rmats":groups})


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    require(q["runtime"]=="4.1.2" and q["direct_output_files_exact"]==36 and q["read_outcomes_exact"],"Upstream model comparison failed")
    require(sum(q["tests"].values())==9 and q["controls"]==dict(missing_runtime=3,zero_read_support=2,incomplete_tables=2),
            "Runtime controls or tests differ")
    for mode, totals_by_mode in (("JC",(8375,374,29)),("JCEC",(8391,420,25))):
        rows=[v for k,v in q["event_tables"]["deposited"].items() if k.endswith("-"+mode)]
        require(len(rows)==5 and tuple(sum(v[k] for v in rows) for k in ("rows","selected","unassessable"))==totals_by_mode,"Study table comparison differs")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(ref["full_generation_readback"] and len(ref["files"])==19 and ref["generation"],"Reference readback missing")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Qualified file changed: "+n)
    group=source["roles"]["rmats"]
    tool=next(t for t in tools if t["id"]=="rmats")
    require(set(tool["papers"])==group.keys() and tool["implementation_status"]=="missing","Unexpected prior rMATS coverage")
    provider=next(t for t in registry if t["id"]=="rmats")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,implementation_status=provider["current_coverage"],
        validation_note="Exact original fits for four human BAMs and complete native selection compared independently on all ten GSE288885 author tables.",
        current_qualification=QUAL,current_documentation="docs/"+GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
        source_role_qualification=SOURCE,new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0)
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        u=next(x for x in p["tools"] if x["tool_id"]=="rmats")
        fields=dict(analysis_role=("Differential splicing analysis" if r["study_execution"] else "Compatibility discussion"),use_summary=r["use_summary"],
            implementation_scope_note=r["scope"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
            evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_edition=r["version"],attribution=("study methods" if r["study_execution"] else "interoperability mentioned"),executed_in_study=r["study_execution"]))
        u.update(fields,version_reported_near_name=r["version"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"rmats")
        if key in reviews: reviews[key].update(fields)
        else:ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="rmats",**fields))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,rmats_fit_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=243,upstream=197,including_existing_adapters=243+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 243 validated tool families (46 native, 197 upstream) · 2,497 reviewed observations · 298 pending observations · 210 missing labels"
    notice=("Differential splicing from aligned reads and deposited P027 results",counts,NOTE,ACTION,GUIDE,"rmats-fit-notice","easyqc-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    sums=checksums(before[SUMS])
    for n,b in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(b).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(h+"  "+n+eol for n,h in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    args=p.parse_args();require(not args.apply or args.xml_cache,"Applying the review requires the frozen full texts")
    before,after=transition(args.xml_cache);update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
