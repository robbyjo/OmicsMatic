"""Publish one native dense PCA subset while preserving the 250-paper estimator-role audit."""
import argparse
import csv
from collections import Counter
import hashlib
import json
from pathlib import PurePosixPath
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


BASE = "602c00004d137b82085f6478a7aba95921fb4b59"
DIR = "docs/literature/scikit-learn/"
SCOPE, REGISTRY = DIR + "CATALOG-SCOPE.json", DIR + "REGISTRY.json"
GUIDE = "literature/scikit-learn/PCA.md"
ENTRY = "src/main/java/org/jlinalg/cli/SklearnCli.java"
CORE = "src/main/java/org/jlinalg/stats/SklearnPca.java"
STATUS = "native-subset-validated"
TOOL = "scikit-learn"
NOTICE = "scikit-learn-pca-notice"
PAPER = "P234"
OPERATION = "sklearn pca"
QUALIFIED = ("Java computes centered dense full-SVD PCA, including scores, loadings, means and explained variance. "
             "The 1.3.2 convention uses sample-side signs and the 1.7.1 full solver uses feature-side signs.")
ACTION = ("Supply finite samples-by-features data with a sample header. Preserve the study's feature order, scaling "
          "and residualization choices. The Java operation runs full SVD. Version 1.7.1 can select covariance_eigh "
          "automatically for tall matrices. Treat null or tied axes as subspaces and inspect study-specific score scaling.")
PENDING = ("The tested library subset covers dense full-SVD PCA in P234. The estimator, benchmark, or "
           "package-list attribution recorded for this article retains its separate unvalidated scope.")
SCIENTIFIC = ["ORIGINAL-PCA-SOURCES.json", "LOCAL-VALIDATION.json", "P234-NATIVE-VALIDATION.json",
              "P234-STUDY.json", "P234-REFERENCES.json", "ORIGINAL-PCA-COMPARISON.json",
              "P234-ORIGINAL-FITS-ARCHIVE.json", "P234-NATIVE-ARCHIVE.json", "ORIGINAL-PCA-BOUNDARIES.json", "P234-PANEL-INDEX.tsv", "P234.md", "PCA.md"]


def valid_commit(value):
    require(bool(re.fullmatch("[a-f0-9]{40}", value or "")), "Supply a 40-character immutable commit")


def scientific_proof(commit):
    valid_commit(commit)
    contents = {name:raw_git(commit, DIR+name) for name in SCIENTIFIC}
    local, original, study = (json.loads(contents[name]) for name in
                              ("LOCAL-VALIDATION.json","ORIGINAL-PCA-SOURCES.json","P234-NATIVE-VALIDATION.json"))
    require(original["status"].lower()=="passed" and set(original["sources"])=={"1.3.2","1.7.1"},
            "Both pinned releases must have verified original PCA source and controls")
    require(local["status"]=="PASS" and study["status"]=="PASS" and
            re.fullmatch("[a-f0-9]{64}",local["jar_sha256"]) and local["jar_sha256"]==study["jar_sha256"],
            "Require the same validated scientific JAR")
    require(local["tests"] and all(row["tests"]>0 and row["failures"]==row["errors"]==row["skips"]==0
                                  for row in local["tests"]) and local["github_actions_used"] is False,
            "Local PCA tests must be nonempty and pass")
    clusters=study["clusters"]
    components=study["principal_components"]
    entries=study["entries"]["scores"]
    error=study["maximum_absolute_error"]["scores"]
    require(all(isinstance(v,int) and v>0 for v in (clusters,components,entries)) and components>=clusters and
            entries%components==0 and 0<=error<1e-8, "Missing or failed whole-blood score comparisons")
    deposited=json.loads(contents["P234-STUDY.json"])
    controls=json.loads(contents["ORIGINAL-PCA-COMPARISON.json"])
    reference=json.loads(contents["P234-REFERENCES.json"])
    archive=json.loads(contents["P234-ORIGINAL-FITS-ARCHIVE.json"])
    boundaries=json.loads(contents["ORIGINAL-PCA-BOUNDARIES.json"])
    native_archive=json.loads(contents["P234-NATIVE-ARCHIVE.json"])
    require(deposited["status"]=="passed" and deposited["sklearn"]=="1.3.2" and
            deposited["solver"]=="full" and deposited["whiten"] is False and not deposited["exclusions_or_errors"] and
            deposited["tissue"]=="Whole_Blood" and deposited["all_source_ids_and_order_matched"],
            "Historical whole-blood source fit has exclusions or uses another solver")
    require(clusters==deposited["completed_clusters"]==deposited["input_clusters"] and
            components==deposited["completed_axes"]==deposited["input_axes"] and
            entries==deposited["compared_sample_axis_values"]==deposited["sample_count"]*components,
            "Packaged and original full-cohort denominators disagree")
    require(deposited["positive_axis_correlations"]==components and deposited["negative_axis_correlations"]==0 and
            deposited["axes_native_sign_l2_max_abs_error_le_1e_6"]==components and
            deposited["source_covariates"]+1==deposited["covariate_design_rank"] and
            0<=deposited["metrics"]["l2_absolute_difference"]["max"]<=1e-6 and
            deposited["metrics"]["source_population_sd_absolute_difference"]["max"]>1,
            "Verify explicitly the scale of deposited score axes and author preprocessing")
    require(controls["status"] in {"passed","passed_with_reported_orientation_ties"} and
            controls["jar_sha256"]==local["jar_sha256"] and
            set(controls["cases"])=={"1.3.2","1.7.1"} and
            controls["direct_cases"]==sum(len(v) for v in controls["cases"].values()) and
            controls["direct_cases"]>=26, "Both actual upstream full-SVD controls and the JAR are required")
    require(all(all(case["sample_and_feature_order_verified"] for case in version.values())
                for version in controls["cases"].values()),"Original/packaged row ordering changed")
    require(boundaries["status"]=="passed" and boundaries["jar_sha256"]==local["jar_sha256"] and
            boundaries["case_count"]==6 and bool(boundaries["cases"]), "Missing genuine boundary-case comparisons")
    require(all(controls["cases"][version][panel]["default_solver_checked"]==solver
                for version,solver in [("1.3.2","full"),("1.7.1","covariance_eigh")]
                for panel in ["p234-cluster-01","p234-cluster-02","p234-cluster-03"]),
            "Source-version automatic solver distinctions must be preserved")
    original_archive=deposited["private_original_result_archive"]
    require(native_archive["status"]=="PASS" and native_archive["completed_full_readback"] and
            native_archive["clusters"]==clusters and native_archive["unique_scientific_members"]==4*clusters and
            original_archive["all_members_read_back"] and original_archive["member_count"]>=2*clusters,
            "Whole-tissue original and native scientific archive readbacks are incomplete")
    require(archive["all_member_readback"] and archive["version"]=="1.3.2" and
            archive["original_score_entries"]==8710 and archive["sample_counts"]==[670]*3,
            "Three independent source fits were not archived")
    ref_files=reference["files"]
    require(len(ref_files)==3 and all(r["full_generation_readback"] and r["project_reference_generation"] and
            re.fullmatch("[0-9a-f]{64}",r["sha256"]) for r in ref_files) and
            reference["public_gt_ex_covariates"]["member_sha256"]==deposited["covariate_member_sha256"],
            "P234 original source and GTEx covariate references must agree with verified reference generation readback")
    index=contents["P234-PANEL-INDEX.tsv"].decode().splitlines()
    require(len(index)==clusters+1 and len(set(index[1:]))==clusters,
            "P234 source cluster index and measured original/native counts differ")
    rows=list(csv.DictReader(index,delimiter="\t"))
    require(len(study["panels"])==clusters and study["reference_version"]=="1.3.2" and
            study["signed_scores_and_loadings_compared_without_reorientation"] is True and
            "full" in study["reference_solver"], "Source sign convention or solver was not preserved")
    for original_row,panel in zip(rows,study["panels"],strict=True):
        require(original_row["panel"]==panel["panel"] and original_row["matrix_sha256"]==panel["matrix_sha256"]
                and int(original_row["genes"])==panel["features"] and int(original_row["samples"])==deposited["sample_count"],
                "Sources and packaged results refer to different cluster inputs")
    require(study["entries"]=={"scores":entries,"means":sum(p["features"] for p in study["panels"]),
            "loadings":sum(p["features"]*p["components"] for p in study["panels"]),"variance":3*components}
            and all(0<=v<1e-8 for v in study["maximum_absolute_error"].values()) and
            set(study["entries"])==set(study["maximum_absolute_error"]), "Incomplete numerical coordinate comparison")
    raw_sources={name:raw_git(commit,name) for name in [ENTRY,CORE]}
    digests={DIR+name:hashlib.sha256(blob).hexdigest() for name,blob in contents.items()}
    digests.update({name:hashlib.sha256(blob).hexdigest() for name,blob in raw_sources.items()})
    return dict(scientific_commit=commit,source_sha256=digests,jar_sha256=local["jar_sha256"],
                versions=["1.3.2","1.7.1"],clusters=clusters,principal_components=components,
                samples=entries//components,score_values=entries,maximum_score_absolute_error=error,
                source_covariates=deposited["source_covariates"],deposited_l2_max_error=deposited["metrics"]["l2_absolute_difference"]["max"],
                population_sd_max_error=deposited["metrics"]["source_population_sd_absolute_difference"]["max"],
                upstream_control_cases=controls["direct_cases"],upstream_boundary_cases=boundaries["case_count"],
                coordinate_counts=study["entries"],maximum_absolute_errors=study["maximum_absolute_error"],
                retained_native_result_members=native_archive["unique_scientific_members"],
                retained_original_result_members=original_archive["member_count"],
                opposite_signed_extremum_ties=controls["opposite_signed_extremum_ties"])


def census_after(prior):
    result=prior.copy()
    for field,change in {"scoped_families":1,"native":1,"missing_labels":-1}.items():
        result[field]+=change
    return result


def handover(raw, prior, current, old_registry, sentence):
    parts=raw.decode().split("\n\n")
    require(parts[0] in {"# Omics toolbox handover, 2026-12-11","# Omics toolbox handover, 2026-12-12"},
            "Unexpected handover title")
    parts[0]="# Omics toolbox handover, 2026-12-12"
    historical=[i for i,block in enumerate(parts) if block.startswith("**Numerical and imaging package review.**")]
    require(len(historical)==1,"Missing numerical package review history")
    old="Each package still needs an independently validated implementation of its documented workflow."
    require(parts[historical[0]].count(old)==1,"Unexpected numerical package status")
    parts[historical[0]]=parts[historical[0]].replace(old,"The other five packages and the remaining "
        "scikit-learn estimators still need independent qualification for their documented paper roles.")
    substitutions={f"**{prior['scoped_families']} tool families**":f"**{current['scoped_families']} tool families**",
                   f"{prior['native']} native Java families":f"{current['native']} native Java families",
                   f"{prior['missing_labels']} missing labels":f"{current['missing_labels']} missing labels",
                   old_registry.removeprefix("docs/literature/"):REGISTRY.removeprefix("docs/literature/")}
    for old,new in substitutions.items():
        require(parts[1].count(old)==1,"Unexpected previous handover census: "+old)
        parts[1]=parts[1].replace(old,new)
    parts[2:2]=["**scikit-learn PCA.** "+sentence+" "+ACTION+" [Qualification](scikit-learn/PCA.md)",
                "**Remaining numerical software.** SciPy appears in 15 papers, NumPy in 10 and statsmodels in six. "
                "The 25 other scikit-learn paper attributions remain outside this qualification. Three list the library without naming an estimator. "
                "[Reviewed paper roles](numerical-package-review/README.md)"]
    return "\n\n".join(parts).encode()


def transition(base, proof=None):
    valid_commit(base)
    before={name:raw_git(base,name) for name in [*META,SUMS,HANDOVER]}
    papers,tools,summary,ledger=(json.loads(before[p]) for p in [*META[:3],META[7]])
    old_registry=summary["current_effective_registry"]
    require(old_registry.startswith("docs/literature/") and PurePosixPath(old_registry).name=="REGISTRY.json" and
            ".." not in PurePosixPath(old_registry).parts and old_registry!=REGISTRY,"Unexpected base registry")
    before[old_registry]=raw_git(base,old_registry)
    providers=json.loads(before[old_registry])
    prior=validate(papers,tools,summary,ledger,providers)
    prior_extension=summary["released_code_extension"].copy()
    require(prior["papers"]==250 and prior["observations"]==prior["reviewed_uses"]==3138 and
            prior["named_labels"]==608 and prior_extension["combined_distinct_tools"]==620 and
            prior_extension["combined_documented_observations"]==3152 and prior_extension["released_code_uses"]==14,
            "Base does not preserve the reviewed 250-paper numerical-package corpus")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    expected=census_after(prior)
    tool,=(t for t in tools if t["id"]==TOOL)
    provider,=(t for t in providers if t["id"]==TOOL)
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and tool["paper_count"]==26,
            "Previous scikit-learn coverage or 26 source roles changed")
    roles=tool["paper_role_coverage"].copy()
    require(set(roles)==set(tool["papers"]) and PAPER in roles,"Missing original P234 role")
    source_views={}
    sentence=(f"The native PCA command was compared with scikit-learn on {proof['clusters']:,} P234 human whole-blood "
              f"gene clusters and {proof['samples']:,} samples, covering {proof['principal_components']:,} principal "
              f"components and {proof['score_values']:,} score values." if proof else
              "The scientific P234 comparison is pending; this in-memory projection carries no published implementation credit.")
    if proof:
        sentence+=(" Released P234 score vectors have unit L2 norm after covariate projection. The published "
                   "helper scales each vector to unit population standard deviation.")
    qualified_note=sentence
    for study in papers:
        pid=study["paper_id"]
        if pid not in roles: continue
        use,=(r for r in study["tools"] if r["tool_id"]==TOOL)
        review,=(r for r in ledger["reviews"] if r.get("pmcid")==study["pmcid"] and r.get("tool_id")==TOOL)
        require(use["use_summary"]==review["use_summary"]==roles[pid] and
                use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"],"Source attribution differs: "+pid)
        for row in [use,review]:
            row["implementation_scope_note"]=qualified_note if pid==PAPER else PENDING
            row["estimator_qualification"]={"record":SCOPE,"status":"tested-PCA-operation" if pid==PAPER else "unvalidated-paper-estimator-or-package-role"}
        source_views[pid]={"use_summary":roles[pid],"primary":{"section":use["evidence_section"]}}
    require(set(source_views)==set(roles),"Paper role views differ")
    for row in [provider,tool]:
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        row.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=QUALIFIED)
    tool.update(implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=QUALIFIED,
                validation_note=ACTION,current_documentation="docs/"+GUIDE,current_qualification=SCOPE,
                native_commands=[OPERATION],public_commands=[OPERATION],study_validation_note=sentence,
                public_CLI_available=True,global_CLI_dispatch_available=True,native_workflow_available=True,
                paper_roles_with_tested_operation=[PAPER],unvalidated_paper_package_roles=sorted(set(roles)-{PAPER}),
                whole_library_implemented=False,full_study_workflows_reproduced=False,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(implementation_status_counts=dict(statuses),current_effective_registry=REGISTRY,sklearn_pca_scope=SCOPE)
    families=summary["integration_family_counts"]
    families.update(native=expected["native"],upstream=expected["upstream"],scoped=expected["scoped_families"],
                    including_existing_adapters=expected["scoped_families"]+statuses["existing-adapter"])
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values()) and
            validate(papers,tools,summary,ledger,providers)==expected and summary["released_code_extension"]==prior_extension,
            "Unexpected scope/count change")
    scope={"status":"verified" if proof else "unpublished-projection","previous_catalog":base,"evidence":proof,
           "prior_counts":prior,"counts":expected,"combined_distinct_tools":620,"combined_documented_observations":3152,
           "new_article_observations":0,"new_native_family_credit":1,"new_upstream_family_credit":0,"tested_paper":PAPER,
           "source_roles_preserved":len(roles),"unvalidated_paper_package_roles":sorted(set(roles)-{PAPER}),
           "source_role_record":tool["source_role_qualification"],"qualification":QUALIFIED,"required_actions":ACTION}
    after={p:encode(x) for p,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,providers,scope])}
    after[HANDOVER]=handover(before[HANDOVER],prior,expected,old_registry,sentence)
    previous_notice=re.search(rb'<body><aside id="([^"]+)"',before[META[8]])
    require(previous_notice is not None,"Current offline-browser notice is missing")
    heading=(f"250 papers · 620 distinct tool names · {expected['scoped_families']} validated families "
             f"({expected['native']} native, {expected['upstream']} upstream) · 3,138 article-text uses plus "
             f"14 released-code uses · 3,152 documented observations · {expected['missing_labels']} missing article-text labels")
    notice=("scikit-learn PCA in P234",heading,sentence,ACTION,GUIDE,NOTICE,previous_notice[1].decode())
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,source_views)],None,notice))
    update_checksums(before,after)
    return before,after,scope


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base",default=BASE)
    cli.add_argument("--study",help="Immutable commit containing qualified scientific sources and measurements")
    mode=cli.add_mutually_exclusive_group(required=True)
    for name in ("plan","apply","check"): mode.add_argument("--"+name,action="store_true")
    args=cli.parse_args()
    if not args.plan and not args.study: cli.error("Apply and check require the immutable scientific evidence commit")
    proof=scientific_proof(args.study) if args.study else None
    previous,outputs,result=transition(args.base,proof)
    if not args.plan: update_outputs(ROOT,DATA,SUMS,previous,outputs,args.apply)
    print(json.dumps(result,sort_keys=True))
