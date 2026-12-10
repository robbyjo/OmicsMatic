"""Qualify kernelshap against the P191 notebook, the original R package and independent empirical controls."""
import argparse
from collections import Counter
import json

import fame_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "747b524d773619a1b83ce331961c5713bb9a1a4a"
DIR = "docs/literature/kernelshap/"
REGISTRY = DIR + "REGISTRY.json"
SCOPE = DIR + "CATALOG-SCOPE.json"
ROLES = DIR + "STUDY-SOURCE-ROLES.json"
NOTEBOOK_AUDIT = DIR + "STUDY-SOURCE.json"
GUIDE = "literature/kernelshap/PAPERS.md"
NOTICE = "kernelshap-notice"
TOOL, PAPER = "kernelshap", "P191"
PMCID, DOI = "PMC13384252", "10.1016/j.ajhg.2026.05.014"
XML = "bbebe3e62f8b9224f40e8de19d2bd1d63234fcaabf742de36a379b05a0750db2"
PARAGRAPH = "5236e4f599b8363313a88fa49600564c28f6541b4f697b946ecd92a5945c74f0"
SUPPORT = "6efcf0cadc385a83d6b2d5d84e5a05ec28b821afa47c324861c14c0d059effea"
SECTION = "Methods / Risk prediction / Shapley Additive Explanations values"
NOTEBOOK = "1067e192b0fb6182ec2f8f58bf1eb282e0090cfb"
ENTRY = "src/main/java/org/jlinalg/cli/KernelShapCli.java"
NATIVE, UPSTREAM = ["kernelshap explain", "kernelshap summarize"], ["kernelshap explain-original"]
STATUS = "native-subset-validated"
ROLE = ("P191 used R kernelshap 0.9.1 to explain six disease models. The released notebook predicted log odds at lambda.min. "
        "It sampled up to 500 held-out participants and 250 training-background participants, stratifying the overall analysis by ancestry and outcome. "
        "Ancestry-specific analyses used the same fitted model with a background from the selected ancestry. "
        "The notebook summed signed contributions within each feature group for each participant before taking the mean absolute value.")
DETAIL = ("Calculate model-agnostic Shapley values against an explicit background or from supplied coalition values. "
          "Summarize individual features and signed groups by output and stratum. The original R adapter also accepts fitted R models.")
QUAL = ("The notebook records R 4.5.0 and glmnet 4.1-8. Table S4 releases 954 coefficient rows across six diseases. "
        "The packaged commands reproduced 6,636 reference attributions from an independent NHANES asthma model and the six "
        "published models evaluated on constructed profiles. All 28 rounded feature-group bars matched the saved notebook. "
        "The original All of Us participant-level analysis requires controlled inputs.")
ACTION = ("For the published log-odds scale, use identity with the linear coefficients or link predictions from the R model. "
          "Supply the relevant training background for each fit. Check convergence before interpreting rankings. "
          "For SKIP3, restore R and the named package. For FAIL2, inspect WARNINGS.md, correct the input and rerun in a new directory.")
HEADLINE = ("250 papers · 601 named tools · 418 validated families (168 native, 250 upstream) · "
            "3,077 reviewed observations · 0 pending · 160 missing labels")


def totals():
    base = previous.totals()
    return dict(base, scoped_families=base["scoped_families"]+1, native=base["native"]+1,
                missing_labels=base["missing_labels"]-1)


def load_base():
    before = {p: raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor census changed")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    return before,papers,tools,summary,ledger,registry


def update_records(papers,tools,summary,ledger,registry):
    tool, = (r for r in tools if r["id"]==TOOL)
    provider, = (r for r in registry if r["id"]==TOOL)
    paper, = (r for r in papers if r["paper_id"]==PAPER)
    use, = (r for r in paper["tools"] if r["tool_id"]==TOOL)
    review, = (r for r in ledger["reviews"] if r["tool_id"]==TOOL)
    require((paper["doi"],paper["pmcid"],paper["xml_sha256"])==(DOI,PMCID,XML) and review["pmcid"]==PMCID,
            "Frozen P191 record changed")
    require((use["evidence_section"],use["evidence_paragraph_index"],use["matched_text"],
             use["version_reported_near_name"])==(SECTION,20,"kernelshap",None)
            and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PARAGRAPH,
            "P191 source role changed")
    require(tool["papers"]==[PAPER] and tool["implementation_status"]==provider["current_coverage"]=="missing",
            "Unexpected predecessor for kernelshap")
    require(use["supporting_evidence"]==review["supporting_evidence"] and
            any(e["paragraph_index"]==30 and e["paragraph_sha256"]==SUPPORT for e in use["supporting_evidence"]),
            "P191 secondary evidence changed")
    require(use["use_summary"]==review["use_summary"] and use["implementation_scope_note"]==review["implementation_scope_note"]
            and "using500" in use["use_summary"] and "coalition/sampling settings are unreported" in use["implementation_scope_note"]
            and use["source_role_qualification"]["native_component_available"] is False, "Unexpected prior P191 review")
    current=dict(method_review=ROLES,notebook_review=NOTEBOOK_AUDIT,notebook_commit=NOTEBOOK,notebook_reported_version="0.9.1",
                 notebook_reported_R="4.5.0",notebook_reported_glmnet="4.1-8",prediction_scale="log odds",
                 background="training sample for the relevant population",native_component_available=True,
                 exact_author_recipe_qualified=False,whole_paper_reproduced=False,historical_all_of_us_rerun=False)
    for row in (use,review):
        fields=("use_summary","implementation_scope_note","source_role_qualification")
        row["superseded_paper_role"]={k:row[k] for k in fields if k in row}
        row.update(use_summary=ROLE,implementation_scope_note=QUAL,source_role_qualification=current)
    tool["superseded_paper_role_qualification"]=tool["paper_role_qualification"]
    tool["paper_role_qualification"]={PAPER:current}
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,current_documentation="docs/"+GUIDE,public_CLI_available=True,
                project_adapter_available=True,global_CLI_dispatch_available=True,source_role_qualification=ROLES,source_roles_reviewed=1,
                paper_role_coverage={PAPER:ROLE},validation_note=ACTION,study_validation_note=QUAL,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,kernelshap_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,registry)==n,"Post-migration totals or providers differ")
    return tool,use


def unchanged(before,papers,tools,ledger,registry):
    old_papers=json.loads(before[META[0]])
    old_ledger=json.loads(before[META[7]])
    # Reverse the recorded correction before comparing every field in the frozen papers and ledger.
    def restore(row):
        if row["tool_id"]!=TOOL:
            return row
        restored=row.copy()
        prior=restored.pop("superseded_paper_role")
        for key in ("use_summary","implementation_scope_note","source_role_qualification"):
            restored.pop(key)
        restored.update(prior)
        return restored
    reconstructed=[dict(p,tools=[restore(u) for u in p["tools"]]) for p in papers]
    require(reconstructed==old_papers,"Original papers or their evidence changed")
    require(dict(ledger,reviews=[restore(u) for u in ledger["reviews"]])==old_ledger,"Original review ledger changed")
    for path,rows in ((META[1],tools),(previous.REGISTRY,registry)):
        require([r for r in json.loads(before[path]) if r["id"]!=TOOL]==[r for r in rows if r["id"]!=TOOL],
                "Unrelated tool or provider changed: "+path)


def verify_evidence(study):
    from kernelshap_evidence import verify_evidence as verify
    return verify(study)


def handover(raw):
    blocks = raw.decode().split("\n\n")
    for old,new in (("**417 tool families**","**418 tool families**"),("167 native","168 native"),
                    ("161 missing labels","160 missing labels"),("fame/REGISTRY.json","kernelshap/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Predecessor handover changed at "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    i, = (i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    require("P191 used kernelshap" in blocks[i],"Priorities changed")
    blocks[i]=("**Remaining software priorities.** P227 used AnnotationHub in its human transcript misexpression analysis. "
               "Review the exact resource and dataset release against the authors' workflow. "
               "MSFragger remains pending for three human proteomics papers until a licensed executable is available. "
               "[MSFragger study records](msfragger/README.md)")
    entry=ROLE+" "+QUAL+" [Study comparisons](kernelshap/PAPERS.md)"
    return "\n\n".join(blocks[:2]+[entry,ACTION+" [Native usage](kernelshap/NATIVE.md)"]+blocks[2:]).encode()


def transition(study=None,preflight=False):
    before,papers,tools,summary,ledger,registry=load_base()
    tool,use=update_records(papers,tools,summary,ledger,registry)
    unchanged(before,papers,tools,ledger,registry)
    hand=handover(before[HANDOVER])
    if preflight:
        return dict(previous_catalog=BASE,counts=totals(),unrelated_records_unchanged=True,qualified_family_credit=1,
                    new_native_family_credit=1,new_upstream_family_credit=0,status="PREFLIGHT_ONLY",
                    scientific_evidence_admitted=False,writes=0)
    scope=verify_evidence(study)
    scope.update(status="PASS",previous_catalog=BASE,counts=totals(),applied_papers=[PAPER],new_observations=0,
                 native_commands=NATIVE,upstream_commands=UPSTREAM,public_commands=NATIVE+UPSTREAM,
                 previous_status="missing",implementation_status=STATUS,qualified_family_credit=1,new_native_family_credit=1,
                 new_upstream_family_credit=0,implementation_scope=DETAIL,required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:encode(x) for p,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=hand
    group=(tool,{PAPER:{"use_summary":use["use_summary"],"primary":{"section":SECTION,"sha256":PARAGRAPH}}})
    notice=("Explaining six disease models with kernelshap in P191",HEADLINE,ROLE+" "+DETAIL+" "+QUAL,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[group],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",help="Full immutable commit containing tested code and empirical comparisons")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight",action="store_true",help="Verify count delta and preserve existing roles in memory")
    mode.add_argument("--plan",action="store_true",help="Verify immutable evidence and preview outputs in memory")
    mode.add_argument("--apply",action="store_true",help="Apply the verified migration to matching predecessor files")
    mode.add_argument("--check",action="store_true",help="Check all generated files and catalog hashes")
    args=parser.parse_args()
    if args.preflight:
        result=transition(preflight=True)
    else:
        before,after=transition(args.study)
        if not args.plan:
            update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        result=dict(counts=totals(),evidence=args.study,paths=sorted(after),applied=args.apply)
    print(json.dumps(result,sort_keys=True))
