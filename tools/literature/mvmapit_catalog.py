"""Qualify the P242 mvMAPIT entry against immutable source and empirical evidence."""
import argparse
from collections import Counter
import hashlib
import json
import re

import bigwig_merge_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "766a0312a009acc4acd51599eae4c4f144dd0bd7"
DIR = "docs/literature/mvmapit/"
REGISTRY = DIR + "REGISTRY.json"
SCOPE = DIR + "CATALOG-SCOPE.json"
ROLES = DIR + "STUDY-SOURCE-ROLES.json"
GUIDE = "literature/mvmapit/PAPERS.md"
NOTICE = "mvmapit-notice"
TOOL, PAPER = "mvmapit", "P242"
PMCID, DOI = "PMC12461027", "10.1016/j.ajhg.2025.07.004"
XML = "35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
PARAGRAPH = "b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a"
SECTION = "Material and methods / Software tools and data sources"
ENTRY = "src/main/java/org/jlinalg/cli/MvmapitCli.java"
NATIVE, UPSTREAM = ["mvmapit univariate"], ["mvmapit univariate-original"]
STATUS = "native-subset-validated"
ROLE = ("P242 used the R mvMAPIT package to run the original univariate MAPIT comparator. "
        "The authors report default software settings unless specified and give no mvMAPIT version. "
        "For real hematology traits they tested SME-selected SNPs in a 10,000-person UK Biobank subset.")
DETAIL = ("Estimate each selected marker's aggregate pairwise interaction component with the remaining markers "
          "for one quantitative trait. The background uses all retained variants.")
QUAL = ("The study publishes selected comparator P values. The public simulation from its software archive provides an independent quantitative check on 200 samples and 100 markers. Rerunning its individual-level UK Biobank models "
        "requires authorized genotypes, phenotypes and the original sample selection.")
ACTION = ("Align dosage and phenotype sample identifiers, supply finite observations and check nonvariable variants "
          "and covariate rank. Use the full intended marker background even for a short focal list. "
          "Use a varying quantitative phenotype. For SKIP3, install the indicated R release in a private library. For FAIL2, correct the inputs or inspect the run log. Review numerical status before interpreting a P value.")
HEADLINE = ("250 papers · 601 named tools · 415 validated families (165 native, 250 upstream) · "
            "3,077 reviewed observations · 0 pending · 163 missing labels")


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
            "Frozen P242 record changed")
    require((use["evidence_section"],use["evidence_paragraph_index"],use["matched_text"],
             use["version_reported_near_name"])==(SECTION,30,"mvmapit",None)
            and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PARAGRAPH,
            "P242 source role changed")
    require(tool["papers"]==[PAPER] and tool["implementation_status"]==provider["current_coverage"]=="missing",
            "Unexpected predecessor for mvMAPIT")
    for row in (use,review):
        row["source_role_qualification"] = dict(method_review=ROLES,paper_release=None,
                                                reported_settings="defaults unless otherwise stated",historical_ukb_rerun=False)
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
    summary.update(current_effective_registry=REGISTRY,mvmapit_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,registry)==n,"Post-migration totals or providers differ")
    return tool,use


def unchanged(before,papers,tools,ledger,registry):
    old_papers=json.loads(before[META[0]])
    old_ledger=json.loads(before[META[7]])
    # The existing locator, use summary and scope note remain byte-for-byte equivalent as JSON values.
    def without_added_role(rows,nested=False):
        clean=[]
        for r in rows:
            row=r.copy()
            if nested:
                row["tools"]=without_added_role(row["tools"])
            elif row["tool_id"]==TOOL:
                row.pop("source_role_qualification",None)
            clean.append(row)
        return clean
    require(without_added_role(papers,True)==without_added_role(old_papers,True),"Existing paper roles changed")
    require(without_added_role(ledger["reviews"])==without_added_role(old_ledger["reviews"])
            and dict(ledger,reviews=[])==dict(old_ledger,reviews=[]),"Previous source reviews changed")
    for path,rows in ((META[1],tools),(previous.REGISTRY,registry)):
        require([r for r in json.loads(before[path]) if r["id"]!=TOOL]==[r for r in rows if r["id"]!=TOOL],
                "Unrelated tool or provider changed: "+path)


def verify_evidence(study):
    from mvmapit_evidence import verify_evidence as verify
    return verify(study)


def handover(raw):
    blocks = raw.decode().split("\n\n")
    for old,new in (("**414 tool families**","**415 tool families**"),("164 native","165 native"),
                    ("164 missing labels","163 missing labels"),("bigwig-merge/REGISTRY.json","mvmapit/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Predecessor handover changed at "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    i, = (i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    require("univariate MAPIT" in blocks[i],"Priorities changed")
    blocks[i]=("**Remaining software priorities.** P242 also introduces sparse marginal epistasis (SME) "
               "and compares FAME. Each needs its own executable and numerical comparison. "
               "The authors publicly deposited SME summary statistics. [P242](https://doi.org/10.1016/j.ajhg.2025.07.004) · "
               "[Study release](https://doi.org/10.5281/zenodo.14607997)")
    entry=ROLE+" "+DETAIL+" "+QUAL+" [Study comparisons](mvmapit/PAPERS.md)"
    return "\n\n".join(blocks[:2]+[entry,ACTION+" [Native usage](mvmapit/NATIVE.md)"]+blocks[2:]).encode()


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
    notice=("mvMAPIT and the P242 marginal epistasis comparison",HEADLINE,ROLE+" "+DETAIL+" "+QUAL,ACTION,GUIDE,NOTICE,previous.NOTICE)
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
