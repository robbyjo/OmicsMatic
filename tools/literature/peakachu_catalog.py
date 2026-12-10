"""Publish the source-qualified Peakachu family in the frozen 250-paper catalog."""
import argparse
import hashlib
import json
from collections import Counter

import mendelianrandomization_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "b4e6b8417b4d4ba1caea4d392aa10ccef85f6f8e"
PACKAGE = "805970b43ad6b4eec03085fab8ab54d7131e0ddd"
STUDY = "fb728c2c20dceeb0310573cb090d5c9605f820d9"
TOOL = "peakachu"
DIR = "docs/literature/peakachu/"
REGISTRY, SCOPE, ROLES = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/PeakachuCli.java"
NATIVE = ["peakachu " + op for op in ("score-chromosome", "pool", "study-union")]
UPSTREAM = ["peakachu " + op + "-original" for op in ("score", "pool", "train", "depth")]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
GUIDE, NOTICE = "literature/peakachu/NATIVE.md", "peakachu-notice"
DETAIL = ("Java scores intrachromosomal contacts from fixed-bin Cooler maps with a portable random forest, pools scored pixels and reproduces the paper's downstream cross-platform loop union. "
          "The Peakachu 2.3 adapter runs original training, scoring, pooling and depth. These operations count as one native family.")
QUALIFIED = ("P003 used Peakachu with human Hi-C, Micro-C, ChIA-PET and PLAC-seq. Java pooling matched all eight fields for 12,200 calls across 21 human runs. "
             "The study's ordered merge reproduced all 287,505 published H1 and HFFc6 union records.")
NOTES = {"P003": "The authors trained and applied loop classifiers by assay, resolution and depth. Measured chromosome 21 contact maps qualify scoring and pooling with available models. The original study-specific forests and hand-selected cutoffs remain unavailable. Both full-genome unions can be reproduced from released component calls."}
ACTION = ("Use the correct genome build, bin size, weighting, model and depth. Authenticate upstream pickle models by SHA-256. Keep the original file order for study-union. "
          "Read WARNINGS.md for empty or skipped outputs. Restore missing data or the Peakachu 2.3 environment for SKIP3. Correct malformed inputs or unsupported formats for FAIL2 and rerun in a fresh directory.")

def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def handover(raw):
    blocks = raw.decode().split("\n\n")
    for before, after in (("**405 tool families**", "**406 tool families**"), ("155 native", "156 native"),
                          ("174 missing labels", "173 missing labels"), ("mendelianrandomization/REGISTRY.json", "peakachu/REGISTRY.json")):
        require(before in blocks[1], "Predecessor handover differs at " + before)
        blocks[1] = blocks[1].replace(before, after, 1)
    old = next(i for i, block in enumerate(blocks) if block.startswith("**Next feasible human omics priority is Peakachu"))
    queue = blocks[old]
    blocks[old] = ("**Next feasible human GWAS priority is Python bgen (P154).** Verify the authors' per-gene BGEN pseudovariant encoding, including allele order, missingness and the dosage of twice the impairment score, against the original package. "
                   "[Rare variant study](https://doi.org/10.1038/s41588-024-01919-z). " + queue[queue.index("BCLConvert (three studies)"):])
    info = [DETAIL + " [Native commands](peakachu/NATIVE.md) · [Original Python commands](peakachu/ORIGINAL.md)",
            QUALIFIED + " " + NOTES["P003"] + " [Study evidence](peakachu/PAPERS.md) · [Loop pools and unions](peakachu/POOL-AND-UNION.md)",
            ACTION + " [Upstream reference restore records](peakachu/ORIGINAL-REFERENCES.json)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()

def evidence(study):
    require(study is not None and len(study) == 40, "Supply the full published scientific commit")
    build_raw = raw_git(PACKAGE, DIR + "BUILD.json")
    build = json.loads(build_raw)
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 21 and
            len(build["packaged_entry_checks"]) == 16, "Packaged test scope changed")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Packaged source differs at " + path)
    hashes = {}
    def report(name):
        raw = raw_git(study, DIR + name)
        hashes[name] = sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    roles = report("SOURCE-ROLES.json")
    require((roles["fixed_papers"], roles["papers_with_a_mention"], roles["direct_uses"]) == (250,1,1) and
            roles["rows"][0]["paper"] == "P003" and len(roles["rows"][0]["methods"]) == 4, "Unexpected paper attribution")
    pools = report("NATIVE-POOL.json")
    require(pools["status"] == "PASS" and pools["jar_sha256"] == jar and
            (pools["human_comparisons_count"], pools["human_loop_rows_compared"], pools["edge_case_chromosomes"]) == (21,12200,60)
            and all(r["same_order_and_all_eight_fields"] for r in pools["human_comparisons"]), "Peakachu pooling differs")
    unions = report("STUDY-UNION.json")
    require(unions["status"] == "PASS" and unions["jar_sha256"] == jar and unions["referenced_objects"] == 41 and
            all(r["source_count"] == 19 and r["byte_identical_to_python"] and r["all_released_coordinate_and_label_records_match"] and
                r["native_rows"] == {"H1":141365,"HFF":146140}[key] for key,r in unions["cell_lines"].items()), "Published unions differ")
    deposit = report("STUDY-DEPOSIT.json")
    require(deposit["all_39_members_equal_pinned_reference"] and len(deposit["compared_members"]) == 39, "Study deposit differs")
    refs = report("STUDY-REFERENCES.json")
    require(refs["complete_exact_generation_readback"] and len(refs["members"]) == 14, "Study projection restore data differ")
    upstream_refs = report("ORIGINAL-REFERENCES.json")
    require(len(upstream_refs["verified_objects"]) == 9 and upstream_refs["total_bytes"] == 1642163098, "Original reference scope changed")
    for name in ("NATIVE.md", "ORIGINAL.md", "PAPERS.md", "POOL-AND-UNION.md", "STUDY-CALLS.tsv", "STUDY-ROLES.json"):
        report(name)
    score = report("NATIVE-COMPARISON.json")
    require(score["status"] == "PASS" and score["jar_sha256"] == jar and score["totals"]["shared_ordered_pixels"] == 42938 and
            score["totals"]["candidates"] == 250029 and score["totals"]["expected_distances"] == 634 and
            score["maximum_absolute_differences"]["probability"] == score["maximum_absolute_differences"]["center_signal"] == 0,
            "GM12878 original score comparison changed")
    direct = report("STUDY-DIRECT.json")
    require(len(direct) == 5 and sum(x["scored_above_0_5"] for x in direct) == 104941, "Study scoring counts differ")
    case = report("STUDY-PACKAGE.json")
    layers = [x for assays in case["results"].values() for x in assays.values()]
    require(case["status"] == "PASS" and case["package_sha256"] == jar and len(layers) == 40 and
            sum(x["reference_rows"] for x in layers) == 227800 and all(x["coordinate_order_identical"] and
                x["max_absolute_probability_error"] == x["max_absolute_center_signal_error"] == 0 for x in layers),
            "Study packaged run differs")
    holdout = report("STUDY-HOLDOUT.json")
    labels = report("STUDY-HELDOUT-LABELS.json")
    require(holdout["heldout"] == labels["chromosome"] == "chr21" and holdout["predicted_pixels"] == 22074 and
            holdout["pool"]["0.90"]["records"] == 595 and labels["distinct_positive_centers"] == 103 and
            labels["control_pairs_across_strata"] == 386, "Held-out PLAC-seq validation differs")
    trees = report("PORTABLE-REFERENCES.json")["objects"]
    require(len(trees) == 3 and sum(t["bytes"] for t in trees) == 31996305 and all(t["full_generation_readback"] for t in trees) and
            all(r["full_readback_passed"] for r in upstream_refs["verified_objects"]), "Reference readback changed")
    trained = report("STUDY-HOLDOUT-PACKAGE.json")
    checks = [x for assay in trained["results"].values() for x in assay.values()]
    require(trained["status"] == "PASS" and trained["package_sha256"] == jar and trained["training"]["byte_identical"] and
            len(trained["training"]["models"]) == 3 and len(checks) == 8 and sum(x["packaged_rows"] for x in checks) == 48432 and
            all(x["coordinate_order_identical"] and x["max_absolute_probability_error"] == x["max_absolute_center_signal_error"] == 0
                for x in checks), "Packaged PLAC-seq holdout changed")
    original = report("ORIGINAL-QUALIFICATION.json")
    require(original["jar_sha256"] == jar, "The original adapter package differs")
    results = original["results"]
    direct_names = ["score-weight","score-raw","depth","trained_scores"] + [
        "pool-"+weight+"-"+str(cutoff) for weight in ("weight","raw") for cutoff in (0.85,0.90,0.95)]
    require(all(results[n]["byte_identical"] for n in direct_names) and results["seeded_training"]["byte_identical"] and
            len(results["seeded_training"]["models_sha256"]) == 3 and results["missing_runtime"] == 3 and
            all(results[n] == 2 for n in ("unauthenticated","digest-mismatch","wrong-resolution")),
            "Original operation, negative-control or seeded model comparisons changed")
    return dict(evidence_commit=PACKAGE, evidence_sha256={"BUILD.json":sha(build_raw)}, package_sha256=jar,
                study_evidence=dict(evidence_commit=study,evidence_sha256=hashes), public_commands=PUBLIC,
                native_commands=NATIVE, upstream_commands=UPSTREAM), roles

def transition(study):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Incorrect predecessor counts")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scope,roles=evidence(study)
    item, = [x for x in tools if x["id"]==TOOL]
    provider, = [x for x in registry if x["id"]==TOOL]
    observed={r["paper"]:r for r in roles["rows"] if r["source_disposition"]=="named_operation"}
    require(set(item["papers"])==set(observed) and set(observed)==set(NOTES) and item["implementation_status"]==
            provider["current_coverage"]=="missing","Predecessor Peakachu census changed")
    methods={}
    notes={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in observed:
            continue
        use, = [x for x in paper["tools"] if x["tool_id"]==TOOL]
        review, = [x for x in ledger["reviews"] if x["pmcid"]==paper["pmcid"] and x["tool_id"]==TOOL]
        row=observed[pid]
        require(row["catalog_evidence_sha256"]==review["evidence_paragraph_sha256"]==use["evidence_paragraph_sha256"],
                "Primary source mismatch for "+pid)
        note = NOTES[pid]
        notes[pid] = note
        for target in (use, review):
            target.update(implementation_scope_note=note)
            target["source_role_qualification"].update(method_review=ROLES, source_method=row["role"])
        methods[pid]={"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,study_validation_note=QUALIFIED,current_documentation="docs/"+GUIDE,public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,public_CLI_available=True,
                project_adapter_available=True,global_CLI_dispatch_available=True,source_role_qualification=ROLES,
                source_roles_reviewed=1,paper_role_coverage=notes,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,peakachu_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction=reconcile_named_coverage(tools,registry)
    require(not any(correction["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Final census changed")
    original_papers=json.loads(before[META[0]])
    original_tools=json.loads(before[META[1]])
    original_reviews=json.loads(before[META[7]])["reviews"]
    original_registry=json.loads(before[previous.REGISTRY])
    for rows,old,key in [(tools,original_tools,"id"),(registry,original_registry,"id"),(ledger["reviews"],original_reviews,"tool_id")]:
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],"Unrelated tool or observation changed")
    def strip_peakachu(rows):
        return [dict(r,tools=[u for u in r["tools"] if u["tool_id"]!=TOOL]) for r in rows]
    require(strip_peakachu(papers)==strip_peakachu(original_papers),"Unrelated paper content changed")
    require(next(r for r in papers if r["paper_id"]=="P181")==next(r for r in original_papers if r["paper_id"]=="P181"),
            "P181 must remain intact")
    excluded = [r["paper"] for r in roles["rows"] if r["source_disposition"] != "named_operation"]
    require(not excluded, "Unexpected exclusion in Peakachu census")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=sorted(observed),
                 new_observations=0, direct_uses=1, resource_only_uncredited=excluded,
                 paper_notes=notes, implementation_scope=DETAIL, required_actions=ACTION, covered_families=[TOOL],
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    headline="250 papers · 600 named tools · 406 validated families (156 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 173 missing labels"
    notice=("Peakachu for human chromatin loop detection",headline,DETAIL+" "+QUALIFIED,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default=STUDY)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plan", action="store_true", help="Verify immutable evidence and calculate the entire catalog transition in memory")
    modes.add_argument("--apply", action="store_true", help="Write the reviewed metadata, ledger, inventory, views and checksums")
    arguments = parser.parse_args()
    before, after = transition(arguments.study)
    if not arguments.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, arguments.apply)
    print(json.dumps(totals(), sort_keys=True))
