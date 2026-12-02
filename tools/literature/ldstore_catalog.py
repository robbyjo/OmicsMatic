"""Publish the three LDstore paper roles and the validated native BCOR extractor."""
import argparse
from collections import Counter
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess

import bedtools_genomecov_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from ldstore.source_roles import PATTERN, collect
from paper_role_publication import add_paper_rows, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "186b917e9306afce439e2ca7c302d249116568fa"
FOLDER = "docs/literature/ldstore"
SOURCE, QUAL, REGISTRY = (FOLDER + "/" + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/LdstoreToolsCli.java"
NOTE = "Native Java extracts ordered, signed regional correlation matrices and allele metadata from existing LDstore 2.0 BCOR v1.1 files. Generating BCOR from imputed dosages remains pending."
ACTION = "Check WARNINGS.md for missing correlations. Match the GWAS cohort, variant order and alleles before fine-mapping. If only BGEN is available, supply a matched BCOR or skip the dependent analysis."
NOTICE = "250 papers · 214 validated tool families (41 native, 173 upstream) · 2,244 reviewed uses · 509 pending uses · 223 missing labels"
GUIDE = "https://github.com/robbyjo/OmicsMatic/blob/main/docs/ldstore.md"
read, encode = prior.read, prior.encode


def totals():
    return dict(prior.totals(), reviewed_uses=2244, pending_uses=509, scoped_families=214, native=41, missing_labels=223)


def qualification():
    src, q = read(ROOT/SOURCE), read(ROOT/QUAL)
    require((src["checked_papers"],src["named_papers"],src["named_paragraphs"]) == (250,3,5), "Incomplete source census")
    comparisons = q["comparisons"]
    require(set(comparisons) == {"loc_1_1","loc_1_96"}, "Unexpected AGES loci")
    for name, n in [("loc_1_1",1107),("loc_1_96",285)]:
        rows = comparisons[name]
        require([(r["mode"],r["variants"]) for r in rows] == [("full",n),("selected",4)], "Incomplete AGES size or selection")
        for r in rows:
            require(r["samples"] == 5656 and r["compared_cells"] == r["variants"]**2 and r["negative_pairs"] > 0
                    and r["all_values_equal"] and r["both_axes_match_z"], "Incomplete data comparison")
    t = q["test_suite"]
    require(int(t["tests"]) >= 3 and all(t[k]=="0" for k in ("errors","failures","skipped")), "Java regressions failed")
    refs = read(ROOT/FOLDER/"REFERENCE-GCS.json")["files"]
    require(len(refs)==4 and q["reference_sha256"]=={n:v["sha256"] for n,v in refs.items() if v["full_generation_readback"]}, "Reference recovery differs")
    for n, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Qualified source changed: "+n)
    return src["papers"]


def transition():
    roles = qualification()
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Preceding catalog changed")
    require(not any(r["tool_id"]=="ldstore" for r in ledger["reviews"]), "Previous LDstore reviews exist")
    for p in papers:
        pid = p["paper_id"]
        uses = [u for u in p["tools"] if u["tool_id"]=="ldstore"]
        require(len(uses)==int(pid in roles), "Unexpected LDstore membership: "+pid)
        if not uses:
            continue
        u,r = uses[0],roles[pid]
        a = r["primary"]
        require((p["pmcid"],p["doi"],p["xml_sha256"],u["evidence_paragraph_sha256"]) ==
                (r["pmcid"],r["doi"],r["xml_sha256"],a["paragraph_sha256"]), "Changed primary source: "+pid)
        support = [v for v in r["paragraphs"] if v!=a]
        review = dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="ldstore",evidence_paragraph_sha256=a["paragraph_sha256"],
                      use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=support)
        ledger["reviews"].append(review)
        u.update(use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=support,
                 source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution=r["attribution"]),
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census")
    d = next(v for v in registry if v["id"]=="ldstore")
    tool = next(v for v in tools if v["id"]==d["id"])
    require(tool["implementation_status"]==d["current_coverage"]=="missing", "Preceding tool status changed")
    d.update(pattern=PATTERN,current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=NOTE)
    tool.update(d,implementation_status=d["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                source_role_qualification=SOURCE,workflow_qualification=QUAL,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Two published LDstore2 matrices and their allele lists matched the packaged Java extraction.")
    summary.update(current_effective_registry=REGISTRY,ldstore_bcor_qualification=QUAL,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)))
    for k in ("native","scoped","including_existing_adapters"):
        summary["integration_family_counts"][k]+=1
    require(validate(papers,tools,summary,ledger,registry)==totals(), "New catalog counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    title = "LDstore regional matrices and study reference cohorts"
    notice = f"# {title}\n\n{NOTICE}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n[Command and controls](../../ldstore.md)\n\n---\n\n"
    for n in META[3:7]:
        body = before[n].decode()
        if n==META[5]:
            body=add_paper_rows(body,"LDstore",roles)
        if n==META[6]:
            body,count=re.subn(r"(?m)^\| LDstore \| 3 \| missing \|[^\r\n]*",lambda _:"| LDstore | 3 | native-subset-validated | "+NOTE+" |",body)
            require(count==1,"Missing LDstore plan row")
        after[n]=(notice+body).encode()
    aside=f'<aside id="ldstore-notice" class="azimuth-current-notice"><h2>{title}</h2><p>{NOTICE}</p><p>{NOTE}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>{html.escape(ACTION)}</p></div><a href="{GUIDE}">Command and study roles</a></aside>'
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            data=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">).*?(</script>)',lambda m:m[1]+data+m[2],page,count=1,flags=re.S)
            marker="['bedtools','samtools','graphpad_prism','scarches','depict'].includes(t.tool_id)"
            require(count==1 and page.count(marker)==1,"Changed browser catalog")
            page=page.replace(marker,marker.replace("['bedtools'","['ldstore','bedtools'"))
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        old,rest=body.split(marker,1)
        require(old.startswith('<aside id="bedtools-genomecov-notice"'),"Changed preceding notice")
        after[n]=(head+"<body>"+aside+"<details><summary>Earlier catalog notices</summary>"+old+"</details>"+marker+rest).encode()
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):
            sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    if args.xml_cache:
        require(collect(args.xml_cache)==read(ROOT/SOURCE),"Frozen paper evidence differs")
    require(not args.apply or args.xml_cache,"--apply requires --xml-cache")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
