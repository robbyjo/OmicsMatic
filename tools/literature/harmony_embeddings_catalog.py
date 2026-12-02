"""Verify and publish the Harmony, imaging and Harmony-PyTorch review."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import bwa_pairing_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from harmony_embeddings.source_roles import NAME,collect
from paper_role_publication import publish_review_views,require,update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="2f73b9041655b75862e2b33b8f2eead9395f1e6f"
FOLDER="docs/literature/harmony-embeddings"
SOURCE,QUAL,REGISTRY=(FOLDER+"/"+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY="src/main/java/org/jlinalg/cli/CellEmbeddingCli.java"
NOTE="Python harmonypy 2.1.0 corrects supplied cell embeddings on Linux using one or multiple categorical covariates, optional theta, clusters and iteration settings. The existing R Harmony 2.0.5 command remains available."
ACTION="Match the article’s package, embedding and batch variables. Check WARNINGS.md before using any output. Revvity Harmony microscopy and the optional Harmony-PyTorch classifier require separate software. The Linux Python comparison covers harmonypy 2.1.0."
NOTICE="250 papers · 214 validated tool families (41 native, 173 upstream) · 2,319 reviewed uses · 441 pending uses · 226 missing labels"
read,encode=prior.read,prior.encode


def totals():
    return dict(prior.totals(),named_labels=459,provider_definitions=498,observations=2760,reviewed_uses=2319,pending_uses=441,missing_labels=226)


def qualification():
    s,q=read(ROOT/SOURCE),read(ROOT/QUAL)
    assert (s["checked_papers"],s["named_papers"],s["named_paragraphs"])==(250,35,55)
    assert len(s["papers"])==31 and set(s["imaging"])=={"P046","P113","P220"} and set(s["pytorch"])=={"P093"}
    c=q["controls"]
    assert all(c[k]["direct_coordinates_exact"]==105000 and c[k]["axes_match"] and c[k]["shuffled_metadata_restored"] for k in ("official","zero-theta","two-covariates"))
    assert c["square"]["direct_coordinates_exact"]==16 and len(c["official"]["r_per_component_correlations"])==30
    assert min(c["official"]["r_per_component_correlations"])==c["official"]["minimum_r"]>=0.99
    assert c["two-covariates"]["category_counts"]=={"donor":3,"split":4} and c["two-covariates"]["clusters"]==12
    assert len(set(q["failed_with_action_and_no_result"]))==6 and q["tests"]==dict(tests=3,errors=0,skipped=0,failures=0)
    assert q["packages"]=={n:v["version"] for n,v in q["wheels"].items()} and q["packages"]["harmonypy"]=="2.1.0"
    refs=read(ROOT/FOLDER/"REFERENCE-GCS.json")
    assert q["reference_source_commit"]==refs["commit"] and len(refs["files"])==3
    assert q["reference_sha256"]=={n:v["sha256"] for n,v in refs["files"].items() if v["full_generation_readback"]}
    for n,d in q["source_sha256_lf"].items():
        assert hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==d,n
    return s


def transition():
    s=qualification()
    role_groups=[s[k] for k in ("papers","imaging","pytorch")]
    roles=s["papers"]|s["imaging"]|s["pytorch"]
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Changed preceding catalog")
    original=next(t for t in tools if t["id"]=="harmony")
    assert set(roles)-set(original["papers"])=={"P161","P228"} and len(original["papers"])==33
    assert not any(r["tool_id"]=="harmony" for r in ledger["reviews"])
    provider=next(t for t in registry if t["id"]=="harmony")
    provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,pattern=NAME,coverage_note=NOTE,
                    disambiguation="Review the instrument and classifier context before crediting a Harmony name match. See "+SOURCE)
    original.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,source_role_qualification=SOURCE,
                    workflow_qualification=QUAL,engine_status={"r":"upstream-adapter-validated","python":"upstream-adapter-validated-on-linux"},
                    validation_note="All 30 PBMC components passed the upstream R-reference correlation threshold. All 315,000 PBMC coordinates from three Python profiles matched direct harmonypy exactly.")
    instruments=[
        ("harmony-imaging","Revvity Harmony","High-content microscopy image analysis",r"(?i)\bHarmony(?:\s+high.content analysis software|\s+4\.8 image analysis|\s+software\b)","Microscope image quantification needs the applicable instrument software, image inputs and measurement settings."),
        ("harmony-pytorch","Harmony-PyTorch","Joint embedding for reference-based cell classification",r"(?i)\bHarmony[- ]PyTorch\b","P093 describes an optional GPU-enabled joint embedding and kNN classifier. This historical implementation and classifier remain pending.")]
    resolved={"harmony":original}
    for ident,name,role,pattern,note in instruments:
        assert not any(t["id"]==ident for t in registry)
        p=dict(id=ident,name=name,role=role,pattern=pattern,current_coverage="missing",existing_source=None,coverage_note=note)
        registry.append(p)
        t=dict(p,implementation_status="missing",implementation_source=None,implementation_scope=note,source_role_qualification=SOURCE,validation_note=note)
        tools.append(t)
        resolved[ident]=t
    groups=[]
    for group in role_groups:
        t=resolved[next(iter(group.values()))["tool_id"]]
        t.update(paper_count=len(group),papers=sorted(group),paper_role_coverage={pid:r["scope"] for pid,r in group.items()})
        groups.append((t,group))
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:continue
        r=roles[pid];a=r["primary"];t=resolved[r["tool_id"]]
        assert (p["doi"],p["pmcid"],p["xml_sha256"])==(r["doi"],r["pmcid"],r["xml_sha256"])
        u=next((v for v in p["tools"] if v["tool_id"]=="harmony"),None)
        if u is None:
            assert pid in {"P161","P228"}
            u=dict(evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],extraction_score=None,
                   usage_context="analysis-method-description",version_reported_near_name="0.09" if pid=="P161" else None,
                   evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
            idx=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>t["name"].casefold()),len(p["tools"]))
            p["tools"].insert(idx,u)
        assert (u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"])
        others=[v for v in r["paragraphs"] if v!=a]
        u.update(tool_id=t["id"],tool=t["name"],analysis_role=t["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others,
                 source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="optional-classifier" if pid=="P093" else "methods"),
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
        ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=t["id"],evidence_paragraph_sha256=a["paragraph_sha256"],
                                      use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others))
    observations=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,harmony_python_qualification=QUAL,distinct_named_tools=len(tools),paper_tool_observations=observations,
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=observations-len(ledger["reviews"]),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)))
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New catalog counts differ")
    after={n:encode(x) for n,x in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Harmony cell integration and high-content imaging",NOTICE,NOTE,ACTION,"harmony-embeddings.md","harmony-embedding-notice","bwa-pairing-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,"Harmony",notice))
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
    if a.xml_cache:require(collect(a.xml_cache)==read(ROOT/SOURCE),"Frozen source evidence differs")
    require(not a.apply or a.xml_cache,"--apply requires a checked XML cache")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
