"""Verify the BEDTools 44-paper review and native genomecov implementation."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess

from ascat_catalog import checksums
from bedtools_genomecov.source_roles import collect
from catalog_count_invariants import validate
from paper_role_publication import add_paper_rows, require, update_outputs
import samtools_merge_catalog as previous

ROOT,META,DATA,SUMS=previous.ROOT,previous.META,previous.DATA,previous.SUMS
BASE="6ed7225f48c191bc6ab425ceff002e40eff76b86"
FOLDER="docs/literature/bedtools-genomecov"
SOURCE,QUAL,REGISTRY=(FOLDER+"/"+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
COVERAGE=DATA+"/bedtools-genomecov-coverage.json"
ENTRY="src/main/java/org/jlinalg/cli/GenomeCoverageCli.java"
GUIDE="https://github.com/robbyjo/OmicsMatic/blob/main/docs/bedtools-genomecov.md"
NOTE="Native Java genomecov produces bedGraph, per-base depth and histograms. Seven papers name genomecov or genomeCoverageBed and an eighth describes per-base depth without naming the subcommand."
ACTION="Confirm the assembly, coordinate convention and scale denominator. Apply the study's alignment filters before calculating depth. Check WARNINGS.md for empty coverage or invalid inputs."
NOTICE="250 papers · 213 validated tool families (40 native, 173 upstream) · 2,241 reviewed uses · 512 pending uses · 224 missing labels"
read,encode=previous.read,previous.encode


def totals():
    return dict(previous.totals(),observations=2753,reviewed_uses=2241,pending_uses=512)


def qualification():
    q,s=read(ROOT/QUAL),read(ROOT/SOURCE)
    require(s["checked_papers"]==250 and s["named_papers"]==len(s["papers"])==44 and s["named_paragraphs"]==76,"Source census changed")
    cases=q["cases"]
    require(q["version"]=="bedtools v2.31.1" and len(cases)==34 and [v["case"] for v in cases]==list(range(1,35)) and
            [v["official_test"] for v in cases[:18]]==list(range(1,19)) and all(v["native_exact_match"] for v in cases),"Incomplete release comparisons")
    require(cases[17]["lines"]==100 and cases[31]["file"]=="aligned.cram","Missing full million-depth or populated CRAM comparison")
    refs=read(ROOT/FOLDER/"REFERENCE-GCS.json")
    require(q["source_commit"]==refs["source_commit"] and len(refs["files"])==15 and
            q["source_sha256"]=={n:r["sha256"] for n,r in refs["files"].items() if r["full_generation_readback"]},"Missing source recovery evidence")
    require(len(q["test_suites"])==3 and all(v["tests"] and v["errors"]==v["skipped"]==v["failures"]==0 for v in q["test_suites"].values()),"Incomplete Java regression checks")
    for n,digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Changed qualified source: "+n)
    return s["papers"]


def transition():
    roles=qualification()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Preceding catalog counts changed")
    tool=next(t for t in tools if t["id"]=="bedtools")
    old={r["pmcid"] for r in ledger["reviews"] if r["tool_id"]=="bedtools"}
    require(set(tool["papers"])==roles.keys()-{"P124"} and old=={roles[p]["pmcid"] for p in ("P061","P163")},"Preceding BEDTools roles changed")
    scopes={}
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:continue
        r=roles[pid]
        a=r["primary"]
        require((p["pmcid"],p["doi"],p["xml_sha256"])==(r["pmcid"],r["doi"],r["xml_sha256"]),"Paper identity differs: "+pid)
        u=next((v for v in p["tools"] if v["tool_id"]=="bedtools"),None)
        if u is None:
            require(pid=="P124" and a["paragraph_index"]==55,"Unexpected new observation")
            u=dict(tool_id="bedtools",tool="BEDTools",analysis_role=tool["role"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
                   matched_text="bedtools2",extraction_score=None,usage_context="analysis-method-description",version_reported_near_name="2.25.0",
                   evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
            idx=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>"bedtools"),len(p["tools"]))
            p["tools"].insert(idx,u)
        require((u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"]),"Primary evidence differs: "+pid)
        others=[v for v in r["paragraphs"] if v!=a]
        scope=r["scope"]
        if r["components"]:scope+=" Related interval commands: "+", ".join(r["components"])+"."
        scopes[pid]=scope
        u.update(source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],components=r["components"],attribution=r["attribution"]),
                 use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=others,
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census")
        if p["pmcid"] not in old:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="bedtools",evidence_paragraph_sha256=a["paragraph_sha256"],
                                          use_summary=r["use_summary"],implementation_scope_note=scope,supporting_evidence=others))
    provider=next(v for v in registry if v["id"]=="bedtools")
    provider["pattern"]=r"(?<![A-Za-z0-9_])(?:BEDTools2?)(?![A-Za-z0-9_])"
    provider["coverage_note"]+=". "+NOTE
    tool.update(pattern=provider["pattern"],papers=sorted(roles),paper_count=len(roles),coverage_note=provider["coverage_note"],implementation_scope=provider["coverage_note"],
                genomecov_implementation_source=ENTRY,genomecov_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage=scopes)
    summary.update(current_effective_registry=REGISTRY,bedtools_genomecov_qualification=QUAL,paper_tool_observations=2753,reviewed_tool_uses=2241,pending_tool_use_reviews=512)
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New catalog counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    require(after[META[7]].startswith(before[META[7]].removesuffix(b"\n  ]\n}\n")+b","),"Earlier reviews changed")
    after[COVERAGE]=encode(dict(source_review=SOURCE,workflow_qualification=QUAL,paper_scopes=scopes,individual_reviews_added=42,newly_identified_use="P124",
                                genomecov_papers=[k for k,v in roles.items() if "genomecov" in v["components"] and k!="P111"],unspecified_per_base_command=["P111"],totals=totals()))
    title="BEDTools genome coverage and paper methods"
    notice=f"# {title}\n\n{NOTICE}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n[Command and controls](../../bedtools-genomecov.md)\n\n---\n\n"
    for n in META[3:7]:
        body=before[n].decode()
        if n==META[5]:body=add_paper_rows(body,"BEDTools",roles)
        if n==META[6]:
            body,count=re.subn(r"(?m)^\| BEDTools \| 43 \|[^\r\n]*",lambda _:"| BEDTools | 44 | native-subset-validated | "+tool["implementation_scope"]+" |",body)
            require(count==1,"Missing BEDTools plan row")
        after[n]=(notice+body).encode()
    aside=f'<aside id="bedtools-genomecov-notice" class="azimuth-current-notice"><h2>{title}</h2><p>{NOTICE}</p><p>{NOTE}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>{html.escape(ACTION)}</p></div><a href="{GUIDE}">Command, paper roles and controls</a></aside>'
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            data=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',lambda m:m[1]+data+m[3],page,count=1,flags=re.S)
            marker="['samtools','graphpad_prism','scarches','depict'].includes(t.tool_id)"
            require(count==1 and page.count(marker)==1,"Catalog browser structure changed")
            page=page.replace(marker,marker.replace("['samtools'","['bedtools','samtools'"))
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        old,rest=body.split(marker,1)
        require(old.startswith('<aside id="samtools-merge-notice"'),"Preceding notice changed")
        after[n]=(head+"<body>"+aside+"<details><summary>Earlier catalog notices</summary>"+old+"</details>"+marker+rest).encode()
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    require(len(sums)==1022,"Checksum population changed")
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


def run(cache,apply):
    if cache:require(collect(cache)==read(ROOT/SOURCE),"Frozen paper evidence differs")
    if apply and not cache:raise ValueError("--apply requires --xml-cache")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,apply)
    return totals()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    print(json.dumps(run(args.xml_cache,args.apply),indent=2))
