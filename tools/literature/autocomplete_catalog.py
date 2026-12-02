"""Publish AutoComplete validation and the three previously uncataloged SoftImpute uses."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import haploreg_catalog as prior
from ascat_catalog import checksums
from autocomplete.source_roles import BASE, PATTERNS, collect
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
FOLDER = "docs/literature/autocomplete/"
REGISTRY, QUAL = FOLDER+"REGISTRY.json", FOLDER+"QUALIFICATION.json"
ENTRY = "src/main/java/org/jlinalg/cli/AutoCompleteCli.java"
NOTE = "AutoComplete 1.0.0 fits a copy-masked autoencoder on numeric phenotypes. Each bootstrap draw retains its own imputed table and portable model. Java applies the trained model offline."
PENDING = "SoftImpute was used for regularized low-rank phenotype imputation in three papers. The ALS solver and paper-specific penalty tuning remain pending."
ACTION = "Read WARNINGS.md before interpreting binary scores. Install the pinned private CPU runtime to fit models. If unavailable, skip training. SoftImpute remains pending."
NOTICE = "250 papers · 216 validated tool families (41 native, 175 upstream) · 2,359 reviewed uses · 407 pending uses · 225 missing labels"
read, encode = prior.read, prior.encode


def totals():
    return dict(prior.totals(), named_labels=460, provider_definitions=499, observations=2766, reviewed_uses=2359,
                pending_uses=407, scoped_families=216, upstream=175)


def qualification():
    q=read(ROOT/QUAL)
    assert (q["fit_rows"],q["target_rows"],q["traits"],q["target_cells"])==(200000,100000,15,1500000)
    assert q["separate_bootstrap_draws"]==q["bootstrap_direct_comparisons"]==10 and q["negative_controls"]["missing-runtime"]=="skipped-dependency-unavailable"
    assert q["binary_score_above_one_verified"] and q["deliberately_hidden"]==sum(v["deliberately_hidden"] for v in q["masked_trait_scores"].values())
    assert q["upstream_score_resamples"]==100 and q["imputed_cells"]==467400
    assert q["tuned_profile"]["exact_training_losses"] and q["tuned_profile"]["jar_sha256"]==q["packaged_jar_sha256"]
    assert q["java_regression"]==dict(tests=2,skipped=0,errors=0,failures=0)
    for name,digest in q["source_sha256_lf"].items():
        assert hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,name
    for f in read(ROOT/FOLDER/"REFERENCE-GCS.json")["files"].values():
        assert f["full_generation_readback"] and f["generation"] and f["sha256"]


def transition():
    qualification()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    groups=[]
    for key in ("autocomplete","softimpute"):
        source=FOLDER+key.upper()+"-SOURCE-ROLES.json"
        roles=read(ROOT/source)["papers"]
        assert set(roles)=={"P115","P118","P147"} and not any(r["tool_id"]==key for r in ledger["reviews"])
        if key=="autocomplete":
            t=next(t for t in tools if t["id"]==key)
            provider=next(p for p in registry if p["id"]==key)
            provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
            t.update(provider,implementation_source=ENTRY,implementation_scope=NOTE,workflow_qualification=QUAL,
                     implementation_status=provider["current_coverage"],validation_note="Archived training and held-out prediction compared on 100,000 simulated participants. All ten bootstrap draws matched separate direct runs.")
        else:
            assert not any(t["id"]==key for t in registry+tools)
            provider=dict(id=key,name="SoftImpute",pattern=PATTERNS[key],role="Regularized low-rank phenotype imputation",
                          current_coverage="missing",existing_source=None,coverage_note=PENDING)
            registry.append(provider)
            t=dict(provider,implementation_source=None,implementation_scope=PENDING,implementation_status="missing",validation_note="Awaiting solver and tuning comparisons.")
            tools.append(t)
        t.update(paper_count=len(roles),papers=sorted(roles),paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},source_role_qualification=source)
        groups.append((t,roles))
        for p in papers:
            r=roles.get(p["paper_id"])
            if r is None:continue
            assert (p["doi"],p["pmcid"],p["xml_sha256"])==(r["doi"],r["pmcid"],r["xml_sha256"])
            a=r["primary"]
            u=next((x for x in p["tools"] if x["tool_id"]==key),None)
            if u is None:
                assert key=="softimpute"
                u=dict(tool_id=key,tool=t["name"],extraction_score=None,version_reported_near_name=None)
                idx=next((i for i,x in enumerate(p["tools"]) if x["tool"].casefold()>t["name"].casefold()),len(p["tools"]))
                p["tools"].insert(idx,u)
            others=[x for x in r["paragraphs"] if x!=a]
            u.update(analysis_role=t["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others,
                     usage_context="discussion-only" if r["attribution"]=="discussion only" else "analysis-method-description",
                     evidence_paragraph_sha256=a["paragraph_sha256"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],evidence_section=a["section"],
                     evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
                     source_role_qualification=dict(operation=r["role"],reported_edition=None,attribution=r["attribution"]),
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id=key,evidence_paragraph_sha256=a["paragraph_sha256"],
                                          use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=others))
    counts=Counter(t["implementation_status"] for t in tools)
    observations=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,autocomplete_qualification=QUAL,distinct_named_tools=len(tools),
                   paper_tool_observations=observations,reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=observations-len(ledger["reviews"]),
                   implementation_status_counts=dict(counts))
    scoped=counts["native-subset-validated"]+counts["upstream-adapter-validated"]
    summary["integration_family_counts"].update(native=counts["native-subset-validated"],upstream=counts["upstream-adapter-validated"],
                                                scoped=scoped,including_existing_adapters=scoped+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("AutoComplete and SoftImpute phenotype imputation",NOTICE,NOTE,ACTION,"autocomplete.md","autocomplete-notice","haploreg-notice")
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
    args=p.parse_args()
    if args.xml_cache:
        for key,v in collect(args.xml_cache).items():
            require(v==read(ROOT/FOLDER/(key.upper()+"-SOURCE-ROLES.json")),"Source role census changed")
    require(not args.apply or args.xml_cache,"Applying requires the source XML cache")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
