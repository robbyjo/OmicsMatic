"""Admit measured SciPy operations while retaining each of the 15 original article attributions."""
import argparse
from collections import Counter
import hashlib
import json
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


BASE = "70e7d8ad94aa3a67c52c9eaa0bac0d302efa3c95"
DIR = "docs/literature/scipy/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
GUIDE = "literature/scipy/README.md"
NOTICE = "scipy-stats-notice"
STATUS = "native-subset-validated"
ENTRY = "src/main/java/org/jlinalg/cli/ScipyStatsCli.java"
OPERATIONS = ("Java implements two-vector Pearson and Spearman tests and the P009 Fisher interval. "
              "The version-checked adapter runs seven original SciPy group tests. SciPy receives one "
              "family credit for its native operations.")
ACTION = ("For correlations supply a labeled samples-by-features matrix and choose the historical release. "
          "SciPy 1.10.0 used the magnitude of the Pearson coefficient in one-sided tests. For corrected "
          "one-sided inference choose 1.10.1. For group tests supply feature, group, sample and value "
          "and an interpreter with the requested SciPy version. Restore missing inputs after exit 3. "
          "After exit 2 inspect the named pair, group or runtime diagnostic.")


def proof(commit):
    require(re.fullmatch("[0-9a-f]{40}",commit), "Specify the exact science commit")
    names=["LOCAL-VALIDATION","ORIGINAL-COMPARISON","GROUP-VALIDATION","P009-STUDY","P014-REFERENCE",
           "P014-ARCHIVE","P234-STUDY","P234-NATIVE-GENOME","P234-NATIVE-DEPOSITED","NATIVE-STUDY-ARCHIVE"]
    records, digests = {}, {}
    for name in names:
        path=DIR+name+".json"
        b=raw_git(commit,path)
        records[name]=json.loads(b)
        digests[path]=hashlib.sha256(b).hexdigest()
    local=records["LOCAL-VALIDATION"]
    jar=local["jar_sha256"]
    require(local["status"]=="PASS" and re.fullmatch("[0-9a-f]{64}",jar) and sum(t["tests"] for t in local["tests"])>=7,
            "Local qualification is incomplete")
    controls,groups,genome=(records[k] for k in ("ORIGINAL-COMPARISON","GROUP-VALIDATION","P234-NATIVE-GENOME"))
    for result in (controls,groups,genome,records["P009-STUDY"],records["P234-NATIVE-DEPOSITED"]):
        require(result["jar_sha256"]==jar and result["status"].lower() in ("pass","passed"), "Package comparison differs")
    require(controls["case_count"]==controls["passed_count"]==284 and controls["failure_count"]==0,"Pair control coverage differs")
    require(groups["P014"]["published_unique_feature_test_pairs"]==200,"Original P014 comparison incomplete")
    require(groups["direct_parameter_cases"] == 56 and groups["source_test_results_checked"] == 112 and
            len(groups["methods"]) == 7 and len(groups["versions"]) == 4,
            "Missing original-release group test comparisons")
    original = records["P234-STUDY"]
    clusters = original["released_cluster_caller"]
    require(clusters["matched_memberships"] == clusters["original_calls"] == clusters["deposited"] == 883
            and clusters["source_only"] == clusters["deposit_only"] == 0 and clusters["denominator"] == 663460,
            "Published cluster memberships differ from released-code replay")
    fractions = original["deposited_comparisons"]["released_expression_versus_deposit"]
    require(fractions["code_fraction"]["within_1e-12"] == 883 and fractions["paper_fraction"]["within_1e-12"] == 876,
            "Missing comparison of manuscript and released-code corrections")
    archive = records["NATIVE-STUDY-ARCHIVE"]
    require(archive["full_member_readback"] and len(archive["members"]) == archive["scientific_tables"] == 25
            and original["private_scientific_archive"]["all_members_verified"]
            and records["P014-REFERENCE"]["complete_generation_readback"]
            and records["P014-ARCHIVE"]["complete_member_readbacks"] == 2,
            "Missing verified original or native result archive")
    g=genome
    require((g["samples"],g["genes"],g["chromosomes"],g["distinct_pairs"])==(670,14090,22,5647666),"Whole Blood scope differs")
    require(sum(r["pairs"] for r in g["panels"])==g["distinct_pairs"] and
            records["P234-NATIVE-DEPOSITED"]["compared_pairs"]==1512,"Pair counts differ")
    age=records["P009-STUDY"]
    require(age["native_values_compared"]==72 and age["matching_figure_values"]==age["readable_figure_values"]==50,
            "Missing P009 direct or displayed comparisons")
    scope_notes={
        "P009":"Compared native Pearson r, two-sided p and the authors’ 95% Fisher intervals for all 18 whole-coronal cell types against their original SciPy 1.8.0 analysis. All 50 readable rounded annotations matched the saved notebook figure.",
        "P014":"Compared the original SciPy adapter against the supplementary table for all 100 metabolites, including ANOVA F and p and Kruskal–Wallis H and p. The paper omits the exact SciPy version.",
        "P234":f"Native Spearman tests matched every one of {g['distinct_pairs']:,} distinct intrachromosomal gene pairs across 22 autosomes and all 1,512 intracluster pairs in the deposited expression. The shared tests used 670 whole-blood samples."
    }
    return dict(science_commit=commit, jar_sha256=jar, source_sha256=digests, measured_notes=scope_notes)


def transition(base, science):
    before,papers,tools,summary,ledger,providers,old_registry,prior,preceding=read_baseline(base)
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    counts=dict(prior,scoped_families=prior["scoped_families"]+1,native=prior["native"]+1,
                missing_labels=prior["missing_labels"]-1)
    ext=summary["released_code_extension"].copy()
    require(prior["observations"]==prior["reviewed_uses"]==3138 and prior["named_labels"]==608 and
            ext["combined_documented_observations"]==3152 and ext["combined_distinct_tools"]==620,
            "Base corpus differs from the reviewed numerical package expansion")
    tool,=(t for t in tools if t["id"]=="scipy")
    provider,=(t for t in providers if t["id"]=="scipy")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and
            tool["paper_count"]==len(tool["paper_role_coverage"])==15,"Unexpected SciPy family or paper count")
    notes=science["measured_notes"]
    roles=tool["paper_role_coverage"]
    views={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:continue
        use,=(u for u in paper["tools"] if u["tool_id"]=="scipy")
        review,=(r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="scipy")
        require(roles[pid]==use["use_summary"]==review["use_summary"] and
                use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"],"Source attribution lost for "+pid)
        for row in (use,review):
            row["implementation_scope_note"]=notes.get(pid,"This article attribution awaits a paper-specific SciPy comparison.")
            row["scipy_qualification"]={"record":SCOPE,"tested_paper_operation":pid in notes}
        views[pid]={"use_summary":roles[pid],"primary":{"section":use["evidence_section"]}}
    require(set(views)==set(roles),"Incomplete paper views")
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        row.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=OPERATIONS)
    tool.update(implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=OPERATIONS,
        native_commands=["scipy-stats correlate"],upstream_commands=["scipy-stats test"],
        public_commands=["scipy-stats correlate","scipy-stats test"],current_qualification=SCOPE,
        current_documentation="docs/"+GUIDE,validation_note=ACTION,public_CLI_available=True,
        global_CLI_dispatch_available=True,native_workflow_available=True,project_adapter_available=True,
        paper_roles_with_tested_operation=sorted(notes),unvalidated_paper_package_roles=sorted(set(roles)-set(notes)),
        whole_library_implemented=False,full_study_workflows_reproduced=False,
        new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,scipy_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=counts["native"],upstream=counts["upstream"],
        scoped=counts["scoped_families"],including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers)==counts and summary["released_code_extension"]==ext,
            "Catalog counts or the released-code extension changed unexpectedly")
    scope=dict(status="verified",previous_catalog=base,counts=counts,prior_counts=prior,evidence=science,
               qualified_scope=OPERATIONS,required_actions=ACTION,source_roles_preserved=15,new_article_observations=0)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,providers,scope])}
    blocks=before[HANDOVER].decode().split("\n\n")
    for a,b in [(f"**{prior['scoped_families']} tool families**",f"**{counts['scoped_families']} tool families**"),
                (f"{prior['native']} native Java families",f"{counts['native']} native Java families"),
                (f"{prior['missing_labels']} missing labels",f"{counts['missing_labels']} missing labels"),
                (old_registry.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))]:
        require(blocks[1].count(a)==1,"Unrecognized handover headline")
        blocks[1]=blocks[1].replace(a,b)
    for i,block in enumerate(blocks):
        if block.startswith("**Remaining numerical software.**"):
            blocks[i]=("**Remaining numerical software.** NumPy appears in ten papers and statsmodels in six. "
                       "Semopy and DiAna each appear in one. Twelve SciPy paper attributions and 25 scikit-learn "
                       "attributions remain outside the measured workflows. [Paper requirements](numerical-package-review/README.md)")
        if block.startswith("**Numerical and imaging package review.**"):
            blocks[i]=("**Numerical and imaging package review.** The 250-paper screen added 59 observations "
                       "across 39 papers. Forty-eight describe analyses, three describe executed comparators "
                       "and eight identify software without assigning a particular operation. "
                       "[Paper evidence](numerical-package-review/README.md)")
    detail=" ".join(notes[k] for k in ("P234","P009","P014"))
    blocks.insert(2,"**SciPy correlations and group tests.** "+detail+" [Commands, comparisons and warnings](scipy/README.md)")
    after[HANDOVER]="\n\n".join(blocks).encode()
    headline=(f"250 papers · 620 distinct names · {counts['scoped_families']} validated families "
              f"({counts['native']} native, {counts['upstream']} upstream) · 3,152 documented observations · "
              f"{counts['missing_labels']} missing article-text labels")
    notice=("SciPy correlations and group tests",headline,detail,ACTION,GUIDE,NOTICE,preceding)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    update_checksums(before,after)
    return before,after,scope


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base",default=BASE)
    p.add_argument("--study",required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    for name in ("plan","apply","check"):
        mode.add_argument("--"+name,action="store_true")
    args=p.parse_args()
    old,new,record=transition(args.base,proof(args.study))
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(record["counts"]))
