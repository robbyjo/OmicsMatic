"""Publish the Visium count-matrix operation and source-reviewed spatial software uses."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import softimpute_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views,require,update_outputs
from visium_matrix.source_roles import BASE,TOOLS,collect

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
FOLDER="docs/literature/visium-matrix/"
QUAL,REGISTRY=FOLDER+"QUALIFICATION.json",FOLDER+"REGISTRY.json"
ENTRY="src/main/java/org/jlinalg/cli/VisiumMatrixCli.java"
NOTE="Java filters classic Visium gene-expression MEX by the recorded tissue calls and feature panel, computes spot QC and image coordinates, and reports per-gene UMI, detection and normalized averages. The licensed FASTQ and image pipeline is skipped."
ACTION="Read WARNINGS.md. P165 reports 3.0.1 while all 32 deposited MEX headers say 2.1.0. P094 names Space Ranger while the linked mapping script invokes Cell Ranger. Original Space Ranger count needs a licensed private Linux installation."
NOTICE="250 papers · 218 validated tool families (42 native, 176 upstream) · 2,385 reviewed uses · 397 pending uses · 229 missing labels"
read,encode=prior.read,prior.encode

def totals():
    return dict(prior.totals(),named_labels=466,provider_definitions=505,observations=2782,reviewed_uses=2385,
                pending_uses=397,scoped_families=218,native=42,missing_labels=229)


def verify_evidence():
    q=read(ROOT/QUAL)
    assert q["raw_probe_matrix"]["all_nonzero_counts_compared"]==13970575
    p=q["study_GSM9779857"]
    assert p["published"]["all_nonzero_counts_compared"]==17278793 and p["paper-qc"]["summary"]["retained_spots"]==3678
    assert p["published"]["gene_summaries_compared"]==19465 and p["published"]["vendor_feature_rows"]>0
    assert q["java_regression"]==dict(tests=5,errors=0,failures=0,skipped=0)
    ref=read(ROOT/FOLDER/"REFERENCE-GCS.json")["files"]
    assert len(ref)==13 and all(r["full_generation_readback"] and r["generation"] for r in ref.values())
    assert read(ROOT/FOLDER/"ORIGINAL-RUNTIME.json")["observed_exit"]==3
    heads=read(ROOT/FOLDER/"P165-MATRIX-HEADERS.json")
    assert len(heads["samples"])==32 and all(x["header_version"]=="spaceranger-2.1.0" for x in heads["samples"].values())
    assert heads["series_sha256"]==ref["GSE334067_family.soft.gz"]["sha256"]
    for name,digest in q["source_sha256_lf"].items():
        assert hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,name


def transition(captured):
    verify_evidence()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous inventory differs")
    groups=[];after={}
    for key,(name,pattern,role) in TOOLS.items():
        source=FOLDER+key.upper()+"-SOURCE-ROLES.json"
        captured_source=captured[key] if captured else read(ROOT/source)
        if key=="spaceranger":
            captured_source["external_evidence"]={
                "P165":"docs/literature/visium-matrix/P165-MATRIX-HEADERS.json",
                "P094_script":"https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/visium/00_mapping/00_cellranger.sh",
                "P094_script_sha256":"592041733c88e62e4aaa863440adda07169807a91e0170bd9f9a851904ac100e"}
        roles=captured_source["papers"]
        after[source]=encode(captured_source)
        if key=="spaceranger":
            t=next(t for t in inventory if t["id"]==key);pr=next(t for t in registry if t["id"]==key)
            assert t["papers"]==sorted(roles) and t["implementation_status"]=="missing"
            pr.update(pattern=pattern,current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=NOTE)
            t.update(pr,implementation_source=ENTRY,implementation_scope=NOTE,implementation_status=pr["current_coverage"],
                     workflow_qualification=QUAL,validation_note="Filtered 1.3.0 MEX counts matched a separate original matrix; a deposited study sample supplied HDF5 and gene-level numerical checks. Original count execution was skipped.")
        else:
            assert not any(x["id"]==key for x in registry+inventory)
            pending="; ".join(dict.fromkeys(r["role"] for r in roles.values()))+". Original software comparison pending."
            pr=dict(id=key,name=name,pattern=pattern,role=role,current_coverage="missing",existing_source=None,coverage_note=pending)
            if key=="loupe-browser":pr["disambiguation"]="A Loupe file alone does not establish browser use; P087 credits LoupeR for export."
            registry.append(pr)
            t=dict(pr,implementation_source=None,implementation_scope=pending,implementation_status="missing",validation_note="Study roles reviewed; execution pending.")
            inventory.append(t)
        t.update(paper_count=len(roles),papers=sorted(roles),paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},source_role_qualification=source)
        groups.append((t,roles))
        for p in papers:
            pid=p["paper_id"]
            if pid not in roles:continue
            r=roles[pid];a=r["primary"]
            assert (p["doi"],p["pmcid"],p["xml_sha256"])==(r["doi"],r["pmcid"],r["xml_sha256"])
            u=next((x for x in p["tools"] if x["tool_id"]==key),None)
            if u is None:
                assert key!="spaceranger"
                u=dict(tool_id=key,tool=name,extraction_score=None,version_reported_near_name=r["edition"])
                ix=next((i for i,x in enumerate(p["tools"]) if x["tool"].casefold()>name.casefold()),len(p["tools"]))
                p["tools"].insert(ix,u)
            others=[x for x in r["paragraphs"] if x!=a]
            u.update(analysis_role=role,use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others,
                     evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],
                     evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
                     usage_context="analysis-method-description",source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study text"),
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
            assert not any(x["pmcid"]==p["pmcid"] and x["tool_id"]==key for x in ledger["reviews"])
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=key,evidence_paragraph_sha256=a["paragraph_sha256"],
                                          use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others))
    counts=Counter(t["implementation_status"] for t in inventory)
    n=sum(len(p["tools"]) for p in papers);scoped=counts["native-subset-validated"]+counts["upstream-adapter-validated"]
    summary.update(current_effective_registry=REGISTRY,visium_matrix_qualification=QUAL,distinct_named_tools=len(inventory),
                   paper_tool_observations=n,reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=n-len(ledger["reviews"]),implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=counts["native-subset-validated"],upstream=counts["upstream-adapter-validated"],
            scoped=scoped,including_existing_adapters=scoped+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"New inventory totals differ")
    after.update({n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,inventory,summary,ledger,registry])})
    notice=("Space Ranger matrix processing and spatial software",NOTICE,NOTE,ACTION,"visium-matrix.md","visium-matrix-notice","softimpute-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires all frozen primary articles")
    before,after=transition(collect(a.xml_cache) if a.xml_cache else None)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
