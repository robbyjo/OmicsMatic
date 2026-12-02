"""Verify the 47-paper Prism review and the packaged four-test Java workflow."""
import argparse
from collections import Counter
import hashlib
import html
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import scarches_catalog as prior
from ascat_catalog import checksums,verify_sums
from catalog_count_invariants import validate
from prism_columns.source_roles import collect

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="456a7dbe9280c816a007802b7fa28229c79fbec4"
FOLDER="docs/literature/prism-columns"
SOURCE,QUAL,REGISTRY=[FOLDER+"/"+x+".json" for x in ("SOURCE-ROLES","QUALIFICATION","REGISTRY")]
COVERAGE=DATA+"/prism-column-coverage.json"
ENTRY="src/main/java/org/jlinalg/cli/ColumnNormalityCli.java"
GUIDE="https://github.com/robbyjo/OmicsMatic/blob/main/docs/column-normality.md"
NOTE="Native Java runs four Prism-style column or residual normality tests. The 47 reviewed papers also report group comparisons, models and plots. Each paper lists its own method and scope."
ACTION="Select the correct independent observations, paired differences or fitted residuals. A greater-than sign in the Lilliefors P column is a bound. Inspect WARNINGS.md and UNAVAILABLE rows for short, constant or numerically unusable groups."
COUNTS="250 papers · 213 validated tool families (40 native, 173 upstream) · 2,153 reviewed uses · 598 pending uses · 224 missing labels"
read,encode,require=prior.prev.read,prior.prev.encoded,prior.prev.require


def totals():
    return dict(prior.totals(),scoped_families=213,native=40,reviewed_uses=2153,pending_uses=598,missing_labels=224)


def qualify(root):
    q=read(root/QUAL)
    g=read(root/FOLDER/"REFERENCE-GCS.json")
    s=read(root/SOURCE)
    require(s["checked_papers"]==250 and s["named_papers"]==len(s["papers"])==47 and s["eligible_software_paragraphs"]==73 and
            len(s["excluded_mentions"])==2,"Invalid paper census")
    require(len(q["examples"])==12 and {(x["case"],x["test"]) for x in q["examples"]}==
            {(c,t) for c in ("coffee_country","coffee_species","working_memory") for t in ("dagostino","anderson","shapiro","lilliefors")}
            and all(x["match"] for x in q["examples"]),"Missing worked Prism comparisons")
    require({k:(v["bytes"],v["sha256"]) for k,v in q["files"].items()}==
            {k:(v["bytes"],v["sha256"]) for k,v in g["files"].items() if v["full_generation_readback"]},"Unverified example files")
    require(sum(v["tests"] for v in q["test_suites"].values())==12 and
            all(v["errors"]==v["failures"]==v["skipped"]==0 for v in q["test_suites"].values()),"Invalid test receipt")
    for n,d in q["source_sha256_lf"].items():
        require(hashlib.sha256((root/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==d,"Changed qualified source: "+n)
    return s["papers"]


def build(root):
    roles=qualify(root)
    def original(name):
        return subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=root)
    dispatch="src/main/java/org/jlinalg/cli/JLinAlgCli.java"
    lines=(root/dispatch).read_bytes().replace(b"\r\n",b"\n").splitlines(keepends=True)
    added=[l for l in lines if b"column-normality" in l or b"return ColumnNormalityCli.run(" in l]
    require(len(added)==3 and b"".join(l for l in lines if l not in added)==original(dispatch).replace(b"\r\n",b"\n"),"Changed shared Java dispatcher")
    prior.sources(root)
    before={n:original(n) for n in [*META,SUMS,prior.REGISTRY]}
    registry=json.loads(before[prior.REGISTRY])
    papers,tools,summary,ledger=[json.loads(before[META[i]]) for i in (0,1,2,7)]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals() and len(checksums(before[SUMS]))==1019,"Invalid preceding catalog")
    previously={r["pmcid"] for r in ledger["reviews"] if r["tool_id"]=="graphpad_prism"}
    require(previously=={roles[p]["pmcid"] for p in ("P040","P082","P215")},"Changed existing Prism reviews")
    methods=read(root/"tools/literature/prism_columns/method_crosswalk.json")
    scopes={}
    details={}
    for p in papers:
        pid=p["paper_id"]
        uses=[u for u in p["tools"] if u["tool_id"]=="graphpad_prism"]
        require(len(uses)==int(pid in roles),"Unexpected Prism membership: "+pid)
        if not uses:continue
        u,r=uses[0],roles[pid]
        require(p["pmcid"]==r["pmcid"] and p["xml_sha256"]==r["xml_sha256"] and u["version_reported_near_name"]==r["original_version_near_name"] and
                any(a["paragraph_index"]==u["evidence_paragraph_index"] and a["paragraph_sha256"]==u["evidence_paragraph_sha256"] for a in r["paragraphs"]),"Paper source changed: "+pid)
        candidates=methods["paper_candidates"].get(pid,[])
        names=r.get("normality_tests",[])
        scope=r["scope"]
        if names:scope+=" Native normality options for the named methods: "+", ".join(names)+"."
        scopes[pid]=scope
        role=dict(operation=r["role"],reported_edition=r["edition"],named_normality_tests=names,
                  attribution=r.get("normality_attribution"),candidate_method_components=candidates,remaining_scope=scope,author_data_reproduced=False)
        details[pid]=role
        u["source_role_qualification"]=role
        if p["pmcid"] in previously:continue
        support=[a for a in r["paragraphs"] if a["paragraph_index"]!=u["evidence_paragraph_index"]]
        review=dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="graphpad_prism",evidence_paragraph_sha256=u["evidence_paragraph_sha256"],
                    use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=support)
        ledger["reviews"].append(review)
        u.update(use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=support,
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census")
    d=next(t for t in registry if t["id"]=="graphpad_prism")
    tool=next(t for t in tools if t["id"]==d["id"])
    require(d["current_coverage"]==tool["implementation_status"]=="missing","Invalid earlier Prism coverage")
    d.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=NOTE)
    tool.update(d,implementation_status=d["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                source_review_qualification=SOURCE,workflow_qualification=QUAL,paper_role_coverage=scopes,paper_role_qualification=details,
                validation_note="All four statistics and probabilities agreed with published Prism examples at display precision. The software control covers normality testing.")
    summary.update(current_effective_registry=REGISTRY,prism_column_qualification=QUAL,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)))
    for k in ("native","scoped","including_existing_adapters"):summary["integration_family_counts"][k]+=1
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Final catalog totals differ")
    after={META[i]:encode(x) for i,x in [(0,papers),(1,tools),(2,summary),(7,ledger)]}
    require(after[META[7]].startswith(before[META[7]].removesuffix(b"\n  ]\n}\n")+b","),"Pre-existing individual reviews were modified")
    after[REGISTRY]=encode(registry)
    after[COVERAGE]=encode(dict(qualification=QUAL,source_review=SOURCE,method_crosswalk=methods,roles=details,
                                individual_reviews_added=44,native_families_added=1,totals=totals()))
    notice=f"# Prism column normality\n\n{COUNTS}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n[Command, comparison and paper roles](../../column-normality.md)\n\n---\n\n"
    for n in META[3:7]:after[n]=notice.encode()+before[n]
    aside=f'<aside id="prism-columns-notice" class="azimuth-current-notice"><h2>Prism column normality</h2><p>{COUNTS}</p><p>{NOTE}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>{html.escape(ACTION)}</p></div><a href="{GUIDE}">Command, comparison and paper roles</a></aside>'
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            data=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',lambda m:m[1]+data+m[3],page,count=1,flags=re.S)
            marker="['scarches','depict'].includes(t.tool_id)"
            require(count==1 and page.count(marker)==1,"Changed paper browser")
            page=page.replace(marker,"['graphpad_prism','scarches','depict'].includes(t.tool_id)")
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        require(body.startswith('<aside id="scarches-notice"') and body.count(marker)==1,"Unexpected browser layout")
        old,content=body.split(marker,1)
        after[n]=(head+"<body>"+aside+'<details id="prism-columns-history"><summary>Earlier catalog notices</summary>'+old+"</details>"+marker+content).encode()
    sums=checksums(before[SUMS])
    for name,b in after.items():
        if name.startswith(DATA+"/"):sums[Path(name).name]=hashlib.sha256(b).hexdigest()
    newline="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(d+"  "+n+newline for n,d in sorted(sums.items())).encode()
    require(len(sums)==1020,"Checksum inventory differs")
    return before,after


def run(cache,apply):
    if cache:require(collect(cache)==read(ROOT/SOURCE),"Frozen source review changed")
    elif apply:raise ValueError("Provide --xml-cache to update the catalog")
    before,after=build(ROOT)
    if apply:
        def current(n):return (ROOT/n).read_bytes() if (ROOT/n).exists() else None
        for n,raw in after.items():require(current(n) in (raw,before.get(n)),"Concurrent edit: "+n)
        verify_sums(ROOT,{n:d for n,d in checksums(before[SUMS]).items() if DATA+"/"+n not in after})
        for n,raw in after.items():
            old=current(n)
            if old==raw:continue
            require(old==before.get(n),"Concurrent change: "+n)
            with TemporaryDirectory(dir=(ROOT/n).parent) as directory:
                f=Path(directory)/"candidate";f.write_bytes(raw);os.replace(f,ROOT/n)
    require(all((ROOT/n).read_bytes()==raw for n,raw in after.items()),"Catalog differs from reviewed transition")
    verify_sums(ROOT,checksums(after[SUMS]))
    return totals()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    print(json.dumps(run(args.xml_cache,args.apply),indent=2))
