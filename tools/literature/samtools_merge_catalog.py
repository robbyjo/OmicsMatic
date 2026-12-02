"""Apply or replay the SAMtools paper review and coordinate merge qualification."""
import argparse
import hashlib
import html
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import prism_columns_catalog as prior
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from samtools_merge.source_roles import collect

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "2af5b873f66fc5ba4da5d6307d737e2ca106ab70"
FOLDER = "docs/literature/samtools-merge"
SOURCE, QUAL, REGISTRY = [FOLDER+"/"+x+".json" for x in ("SOURCE-ROLES","QUALIFICATION","REGISTRY")]
COVERAGE = DATA+"/samtools-merge-coverage.json"
ENTRY = "src/main/java/org/jlinalg/cli/SamCoordinateMerge.java"
GUIDE = "https://github.com/robbyjo/OmicsMatic/blob/main/docs/samtools-merge.md"
NOTICE = "250 papers · 213 validated tool families (40 native, 173 upstream) · 2,199 reviewed uses · 553 pending uses · 224 missing labels"
NOTE = "SAMtools 1.24 coordinate merge combines sorted SAM/BAM files and retains read-group and program provenance. Eight papers pooled alignments. One additional paper declares the software edition without identifying a command."
ACTION = "List the input files for the intended donor, replicate or cell type. Check reference lengths and coordinate order. Inspect WARNINGS.md for tags dropped by SAMtools because their header entries are missing."
read, encode, require = prior.read, prior.encode, prior.require


def totals():
    return dict(prior.totals(), observations=2752, reviewed_uses=2199, pending_uses=553)


def qualification():
    q, s = read(ROOT/QUAL), read(ROOT/SOURCE)
    require(s["named_papers"]==52 and s["named_paragraphs"]==67 and len(s["excluded"])==2 and s["checked_papers"]==250,"Changed paper census")
    require({x["format"] for x in q["cases"]}=={"sam","bam"} and len(q["cases"])==2 and
            all(x["exact_upstream_comparison"] and (x["records"],x["source_read_groups"],x["orphan_program_tags_removed"],x["matched_lines"])==(40,9,5,58) for x in q["cases"]),"Invalid regression cases")
    require(q["runtime"]==["samtools 1.24","Using htslib 1.24"] and sum(t["tests"] for t in q["test_suites"].values())==16 and
            all(t["errors"]==t["failures"]==t["skipped"]==0 for t in q["test_suites"].values()),"Invalid runtime or tests")
    for n, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Changed qualified source: "+n)
    refs=read(ROOT/FOLDER/"REFERENCE-GCS.json")["files"]
    require(q["source_sha256"]=={n:r["sha256"] for n,r in refs.items() if r["full_generation_readback"]},"Reference files changed")
    return s["papers"]


def paper_catalog(body, roles):
    sections=re.split(r"(?m)(?=^## P\d{3}:)",body)
    seen=set()
    for index,section in enumerate(sections):
        pid=section[3:7]
        if pid not in roles:continue
        role=roles[pid]
        row="| SAMtools | "+role["use_summary"]+" | "+role["primary"]["section"]+" |"
        section,n=re.subn(r"(?m)^\| SAMtools \|[^\r\n]*",lambda _:row,section)
        if n==0:
            anchor=re.search(r"(?m)^\| --- \| --- \| --- \|\r?$",section)
            require(anchor is not None,"Missing Markdown table: "+pid)
            pos=anchor.end()
            section=section[:pos]+"\n"+row+section[pos:]
        require(n<=1,"Duplicate Markdown row: "+pid)
        sections[index]=section
        seen.add(pid)
    require(seen==roles.keys(),"Missing paper sections in Markdown")
    return "".join(sections)


def transition():
    roles=qualification()
    def original(n):return subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
    before={n:original(n) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Preceding catalog differs")
    old={r["pmcid"] for r in ledger["reviews"] if r["tool_id"]=="samtools"}
    tool=next(t for t in tools if t["id"]=="samtools")
    require(len(old)==6 and set(tool["papers"])==roles.keys()-{"P082"},"Unexpected preceding paper set")
    scopes={}
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:continue
        r=roles[pid]
        a=r["primary"]
        require((r["xml_sha256"],r["pmcid"],r["doi"])==(p["xml_sha256"],p["pmcid"],p["doi"]),"Changed paper: "+pid)
        u=next((u for u in p["tools"] if u["tool_id"]=="samtools"),None)
        if u is None:
            require(pid=="P082" and r["attribution"]=="declared-software-only","Unexpected new record")
            u=dict(tool_id="samtools",tool="SAMtools",analysis_role="Reported analysis software",evidence_section=a["section"],
                   evidence_paragraph_index=a["paragraph_index"],matched_text="SAMtools",extraction_score=None,
                   usage_context="author-declared-software-list; operation-unspecified",version_reported_near_name="1.3.1",
                   evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
            insert_at=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>"samtools"),len(p["tools"]))
            p["tools"].insert(insert_at,u)
        require((u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"]),"Primary anchor differs: "+pid)
        support=[x for x in r["paragraphs"] if x!=a]
        scope=r["scope"]
        if r["components"]:scope+=" Available components: "+", ".join("sam-"+c for c in r["components"])+"."
        scopes[pid]=scope
        u.update(source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],components=r["components"],attribution=r["attribution"]),
                 use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=support,
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census")
        if p["pmcid"] not in old:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="samtools",evidence_paragraph_sha256=a["paragraph_sha256"],
                                          use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=support))
    provider=next(t for t in registry if t["id"]=="samtools")
    provider["coverage_note"]+=" "+NOTE
    tool.update(papers=sorted(roles),paper_count=len(roles),coverage_note=provider["coverage_note"],implementation_scope=provider["coverage_note"],
                merge_implementation_source=ENTRY,source_role_qualification=SOURCE,merge_qualification=QUAL,paper_role_coverage=scopes)
    summary.update(current_effective_registry=REGISTRY,samtools_merge_qualification=QUAL,paper_tool_observations=2752,reviewed_tool_uses=2199,pending_tool_use_reviews=553)
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New catalog totals differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    require(after[META[7]].startswith(before[META[7]].removesuffix(b"\n  ]\n}\n")+b","),"Previous ledger prefix differs")
    after[COVERAGE]=encode(dict(source_review=SOURCE,workflow_qualification=QUAL,roles=roles,individual_reviews_added=46,
                                newly_identified_declaration="P082",merge_papers=[p for p,r in roles.items() if "merge" in r["components"]],totals=totals()))
    notice="# SAMtools coordinate merge and paper review\n\n"+NOTICE+".\n\n"+NOTE+"\n\n**Warnings and required actions**\n\n"+ACTION+"\n\n[Command and controls](../../samtools-merge.md)\n\n---\n\n"
    for n in META[3:7]:
        body=before[n].decode()
        if n==META[5]:body=paper_catalog(body,roles)
        if n==META[6]:
            body,num=re.subn(r"(?m)^\| SAMtools \| 51 \|[^\r\n]*",lambda _:"| SAMtools | 52 | upstream-adapter-validated | "+tool["implementation_scope"]+" |",body)
            require(num==1,"Missing implementation-plan row")
        after[n]=(notice+body).encode()
    aside='<aside id="samtools-merge-notice" class="azimuth-current-notice"><h2>SAMtools coordinate merge</h2><p>'+NOTICE+'</p><p>'+NOTE+'</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>'+html.escape(ACTION)+'</p></div><a href="'+GUIDE+'">Command, source review and controls</a></aside>'
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            data=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',lambda m:m[1]+data+m[3],page,count=1,flags=re.S)
            marker="['graphpad_prism','scarches','depict'].includes(t.tool_id)"
            require(count==1 and page.count(marker)==1,"Changed catalog renderer")
            page=page.replace(marker,"['samtools','graphpad_prism','scarches','depict'].includes(t.tool_id)")
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        old,rest=body.split(marker,1)
        require(old.startswith('<aside id="prism-columns-notice"'),"Changed catalog notice")
        after[n]=(head+"<body>"+aside+'<details><summary>Earlier catalog notices</summary>'+old+"</details>"+marker+rest).encode()
    sums=checksums(before[SUMS])
    for n,raw in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(raw).hexdigest()
    require(len(sums)==1021,"Unexpected checksum count")
    newline="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+newline for k,v in sorted(sums.items())).encode()
    return before,after


def run(cache,apply):
    if cache:require(collect(cache)==read(ROOT/SOURCE),"Paper evidence differs")
    if apply and not cache:raise ValueError("--apply requires --xml-cache")
    before,after=transition()
    def current(n):return (ROOT/n).read_bytes() if (ROOT/n).exists() else None
    if apply:
        for n,raw in after.items():require(current(n) in (raw,before.get(n)),"Concurrent edit: "+n)
        verify_sums(ROOT,{n:d for n,d in checksums(before[SUMS]).items() if DATA+"/"+n not in after})
        for n,raw in after.items():
            if current(n)==raw:continue
            with TemporaryDirectory(dir=(ROOT/n).parent) as tmp:
                f=Path(tmp)/"candidate";f.write_bytes(raw)
                require(current(n)==before.get(n),"Concurrent edit: "+n)
                os.replace(f,ROOT/n)
    require(all(current(n)==raw for n,raw in after.items()),"Catalog differs from verified transition")
    verify_sums(ROOT,checksums(after[SUMS]))
    return totals()


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path)
    cli.add_argument("--apply",action="store_true")
    args=cli.parse_args()
    print(json.dumps(run(args.xml_cache,args.apply),indent=2))
