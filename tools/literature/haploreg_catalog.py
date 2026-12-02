"""Publish the HaploReg integration and the bcl2fastq2 name audit against a fixed catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import picard_liftover_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from haploreg.source_roles import BASE,PATTERNS,collect
from paper_role_publication import publish_review_views,require,update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
FOLDER="docs/literature/haploreg"
QUAL,REGISTRY=FOLDER+"/QUALIFICATION.json",FOLDER+"/REGISTRY.json"
SOURCES={"haploreg":FOLDER+"/SOURCE-ROLES.json","bcl2fastq":FOLDER+"/BCL2FASTQ-SOURCE-ROLES.json"}
ENTRY="src/main/java/org/jlinalg/cli/HaploRegToolsCli.java"
NOTE="HaploReg v4.2 supplies variant annotations, chromatin states, gene distances and population-specific LD through the Broad service or a verified saved response. Unreported LD pairs retain missing values."
BCL="Twelve papers name bcl2fastq or Bcl2fastq2. Original converter execution is skipped. Supply an eligible licensed installation, an instrument run folder and its sample sheet before conversion."
ACTION="Inspect queries.tsv, pairs.tsv and WARNINGS.md. An absent LD pair cannot establish zero correlation. For restricted access use a matching HaploReg snapshot or skip the lookup. bcl2fastq conversion remains skipped."
NOTICE="250 papers · 215 validated tool families (41 native, 174 upstream) · 2,353 reviewed uses · 410 pending uses · 225 missing labels"
read,encode=prior.read,prior.encode


def totals():
    return dict(prior.totals(),observations=2763,reviewed_uses=2353,scoped_families=215,upstream=174,missing_labels=225)


def qualification():
    q=read(ROOT/QUAL)
    assert q["reference_objects"]==26 and len(q["negative_controls"])==9
    assert q["java_regression"]==dict(tests=2,errors=0,failures=0,skipped=0)
    profiles=q["profiles"]
    assert set(profiles)=={"annotations","eur","afr","asn","amr"}
    assert all(p["live_and_snapshot_tables_equal"] and p["html_variant_comparisons"]==p["result_records"] for p in profiles.values())
    assert sum(p["result_records"] for p in profiles.values())==262
    assert profiles["annotations"]["gene_records_compared"]==8 and profiles["annotations"]["chromatin_records_compared"]==198
    assert profiles["eur"]["pairs"][1]["status"]=="not-returned-over-250kb-on-hg38" and profiles["eur"]["pairs"][1]["r2"]==""
    assert q["missing_coordinate"]["variant"]=="rs201107526" and not q["missing_coordinate"]["pos_hg38"]
    assert all(v["full_generation_readback"] and v["generation"] for v in read(ROOT/FOLDER/"REFERENCE-GCS.json")["files"].values())
    for n,digest in q["source_sha256_lf"].items():
        assert hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,n


def transition():
    qualification()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Preceding catalog differs")
    reviewed={(v["pmcid"],v["tool_id"]):v for v in ledger["reviews"]}
    groups=[]
    for key in ("haploreg","bcl2fastq"):
        t=next(v for v in tools if v["id"]==key)
        pr=next(v for v in registry if v["id"]==key)
        source=read(ROOT/SOURCES[key]);roles=source["papers"]
        assert source["checked_papers"]==250 and set(roles)-set(t["papers"])==({"P005","P054"} if key=="bcl2fastq" else set())
        details=NOTE if key=="haploreg" else BCL
        assert t["implementation_status"]=="missing"
        pr.update(pattern=PATTERNS[key],coverage_note=details)
        if key=="haploreg":
            pr.update(existing_source=ENTRY,current_coverage="upstream-adapter-validated")
            t.update(implementation_status="upstream-adapter-validated",workflow_qualification=QUAL,implementation_source=ENTRY,
                     validation_note="All 262 variant rows matched the independent Broad HTML views. Four population profiles and annotation-only lookups matched saved-source replay.")
        t.update(pr,implementation_scope=details,source_role_qualification=SOURCES[key],paper_count=len(roles),papers=sorted(roles),
                 paper_role_coverage={pid:r["scope"] for pid,r in roles.items()})
        groups.append((t,roles))
        for p in papers:
            pid=p["paper_id"]
            if pid not in roles:continue
            r=roles[pid];a=r["primary"]
            assert (p["doi"],p["pmcid"],p["xml_sha256"])==(r["doi"],r["pmcid"],r["xml_sha256"])
            u=next((v for v in p["tools"] if v["tool_id"]==key),None)
            if u is None:
                assert key=="bcl2fastq" and pid in {"P005","P054"}
                u=dict(tool_id=key,tool=t["name"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],
                       extraction_score=None,usage_context="analysis-method-description",version_reported_near_name="2.17" if pid=="P005" else "2.20.0",
                       evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
                idx=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>t["name"].casefold()),len(p["tools"]))
                p["tools"].insert(idx,u)
            assert (u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"])
            others=[v for v in r["paragraphs"] if v!=a]
            u.update(analysis_role=t["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others,
                     source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="methods"),
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
            entry=dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=key,evidence_paragraph_sha256=a["paragraph_sha256"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others)
            if (p["pmcid"],key) in reviewed:reviewed[(p["pmcid"],key)].update(entry)
            else:ledger["reviews"].append(entry)
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,haploreg_qualification=QUAL,paper_tool_observations=sum(len(p["tools"]) for p in papers),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=410,implementation_status_counts=dict(counts))
    integration=summary["integration_family_counts"]
    integration.update(native=counts["native-subset-validated"],upstream=counts["upstream-adapter-validated"],scoped=215,including_existing_adapters=215+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("HaploReg variant annotation and linkage disequilibrium",NOTICE,NOTE,ACTION,"haploreg.md","haploreg-notice","picard-liftover-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    if a.xml_cache:
        captured=collect(a.xml_cache)
        for key,name in SOURCES.items():require(captured[key]==read(ROOT/name),"Frozen source evidence differs: "+key)
    require(not a.apply or a.xml_cache,"--apply requires verified source articles")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
