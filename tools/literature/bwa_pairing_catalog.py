"""Publish the BWA paper review, BWA-meth correction and edition-specific pairing controls."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import ldstore_catalog as prior
from ascat_catalog import checksums
from bwa_pairing.source_roles import BWA, METH, collect
from catalog_count_invariants import validate
from paper_role_publication import add_paper_rows, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="d379f27a9550a25d73d2301fdbb0b85d7b93cddb"
FOLDER="docs/literature/bwa-pairing"
SOURCE,QUAL,REGISTRY=(FOLDER+"/"+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY="src/main/java/org/jlinalg/cli/ReadAlignmentCli.java"
NOTE="BWA 0.7.17-r1188 and 0.7.19-r1273 support indexed MEM and backtrack alignment. Paired MEM supports a supplied forward–reverse insert distribution, including the liver caQTL study’s -M -I 250,150."
ACTION="Check WARNINGS.md and select the paper’s edition, reference, algorithm and library pairing. BWA-meth for bisulfite data remains pending. Confirm the unusual release identifiers in P203 and P248 before rerunning them."
NOTICE="250 papers · 214 validated tool families (41 native, 173 upstream) · 2,284 reviewed uses · 474 pending uses · 224 missing labels"
GUIDE="https://github.com/robbyjo/OmicsMatic/blob/main/docs/bwa-pairing.md"
read,encode=prior.read,prior.encode


def totals():
    return dict(prior.totals(),named_labels=457,provider_definitions=496,observations=2758,reviewed_uses=2284,pending_uses=474,missing_labels=224)


def qualified():
    src,q=read(ROOT/SOURCE),read(ROOT/QUAL)
    assert (src["checked_papers"],src["named_paragraphs"],len(src["papers"]),list(src["bwa_meth"]))==(250,60,42,["P174"])
    assert q["wrong_runtime_exit"]==3 and q["mixed_index_exit"]==2
    assert set(q["releases"])=={"0.7.17-r1188","0.7.19-r1273"}
    for version,release in q["releases"].items():
        cases=release["cases"]
        assert release["build"]["version"]==version and release["index_components_exact"]==5
        assert set(cases)=={"inferred","p187","p187-no-M","mean","explicit-max","explicit-limits","backtrack-single","backtrack-pair"}
        assert all(v["all_records_and_tags_agree"] and v["sam_records"]>0 for v in cases.values())
        assert len(cases["p187"]["proper_names"])==6 and not cases["inferred"]["proper_names"]
        assert cases["p187"]["secondary"]==cases["p187-no-M"]["supplementary"]==1
    assert q["tests"]=={"tests":2,"failures":0,"skipped":0,"errors":0}
    for n,d in q["source_sha256_lf"].items():
        assert hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==d,n
    return src


def transition():
    src=qualified()
    roles=src["papers"]|src["bwa_meth"]
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog has changed")
    tool=next(t for t in tools if t["id"]=="bwa")
    original=set(tool["papers"])
    assert (set(src["papers"])-original)=={"P082","P111","P136","P215","P248"} and original-set(src["papers"])=={"P174"}
    reviews={(r["pmcid"],r["tool_id"]) for r in ledger["reviews"]}
    wrapper=dict(id="bwa-meth",name="BWA-meth",pattern=METH,role="Bisulfite-aware read alignment",
                 current_coverage="missing",existing_source=None,coverage_note="Bisulfite-aware reference conversion, mapping and strand handling require a separate BWA-meth workflow.")
    assert all(v["id"]!=wrapper["id"] for v in registry)
    registry.append(wrapper)
    provider=next(t for t in registry if t["id"]=="bwa")
    provider.update(current_coverage="upstream-adapter-validated",pattern=BWA,existing_source=ENTRY,coverage_note=NOTE)
    tool.update(provider,papers=sorted(src["papers"]),paper_count=42,implementation_scope=NOTE,source_role_qualification=SOURCE,
                workflow_qualification=QUAL,paper_role_coverage={k:r["scope"] for k,r in src["papers"].items()},
                validation_note="Paired MEM and single/paired backtrack records and alignment tags matched direct original runs in both tagged editions. BWA-MEM2 is cataloged separately.")
    tools.append(dict(wrapper,paper_count=1,papers=["P174"],implementation_status="missing",implementation_source=None,
                      implementation_scope=wrapper["coverage_note"],source_role_qualification=SOURCE,
                      validation_note="P174 explicitly names BWA-meth. Its runtime and methylation alignment remain pending."))
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:continue
        r=roles[pid]
        ident=r["tool_id"]
        a=r["primary"]
        assert (p["xml_sha256"],p["pmcid"],p["doi"])==(r["xml_sha256"],r["pmcid"],r["doi"])
        u=next((u for u in p["tools"] if u["tool_id"]=="bwa"),None)
        if u is None:
            assert pid not in original
            u=dict(tool_id="bwa",tool="BWA",analysis_role=tool["role"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
                   matched_text=a["matched_text"],extraction_score=None,usage_context="analysis-method-description",
                   version_reported_near_name=r["edition"] if pid in {"P111","P248"} else None,
                   evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
            index=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>"bwa"),len(p["tools"]))
            p["tools"].insert(index,u)
        assert (u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"])
        if ident==wrapper["id"]:
            assert pid=="P174" and (p["pmcid"],"bwa") not in reviews
            u.update(tool_id=ident,tool=wrapper["name"],matched_text=a["matched_text"],analysis_role=wrapper["role"])
        others=[v for v in r["paragraphs"] if v!=a]
        u.update(use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others,
                 source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="methods"),
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census")
        if (p["pmcid"],ident) not in reviews:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=ident,evidence_paragraph_sha256=a["paragraph_sha256"],
                                          use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others))
    observations=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,bwa_pairing_qualification=QUAL,distinct_named_tools=len(tools),
                   paper_tool_observations=observations,reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=observations-len(ledger["reviews"]),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)))
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New catalog counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    title="BWA alignment across 42 papers and the separate BWA-meth workflow"
    notice=f"# {title}\n\n{NOTICE}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n[Command and comparisons](../../bwa-pairing.md)\n\n---\n\n"
    for n in META[3:7]:
        body=before[n].decode()
        if n==META[5]:
            sections=re.split(r"(?m)(?=^## P\d{3}:)",body)
            idx=next(i for i,s in enumerate(sections) if s.startswith("## P174:"))
            sections[idx],count=re.subn(r"(?m)^\| BWA \|", "| BWA-meth |",sections[idx])
            require(count==1,"The old P174 BWA row is missing")
            body=add_paper_rows(add_paper_rows("".join(sections),"BWA",src["papers"]),"BWA-meth",src["bwa_meth"])
        if n==META[6]:
            body,count=re.subn(r"(?m)^\| BWA \| 38 \|[^\r\n]*",lambda _:"| BWA | 42 | upstream-adapter-validated | "+NOTE+" |\n| BWA-meth | 1 | missing | "+wrapper["coverage_note"]+" |",body)
            require(count==1,"Missing BWA implementation row")
        after[n]=(notice+body).encode()
    aside=f'<aside id="bwa-pairing-notice" class="azimuth-current-notice"><h2>{title}</h2><p>{NOTICE}</p><p>{NOTE}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>{ACTION}</p></div><a href="{GUIDE}">Command and study roles</a></aside>'
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            data=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">).*?(</script>)',lambda m:m[1]+data+m[2],page,count=1,flags=re.S)
            marker="['ldstore','bedtools','samtools','graphpad_prism','scarches','depict'].includes(t.tool_id)"
            require(count==1 and page.count(marker)==1,"Changed browser catalog")
            page=page.replace(marker,marker.replace("['ldstore'","['bwa','bwa-meth','ldstore'"))
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        old,rest=body.split(marker,1)
        require(old.startswith('<aside id="ldstore-notice"'),"Changed preceding notice")
        after[n]=(head+"<body>"+aside+"<details><summary>Earlier catalog notices</summary>"+old+"</details>"+marker+rest).encode()
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    if args.xml_cache:require(collect(args.xml_cache)==read(ROOT/SOURCE),"Frozen paper evidence differs")
    require(not args.apply or args.xml_cache,"--apply requires a verified XML cache")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
