"""Admit one MendelianRandomization family against an immutable catalog predecessor."""
import argparse
import csv
from collections import Counter
import hashlib
import json

import ggplot2_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.previous.raw_git, previous.previous.encode
BASE = "5c0c6aeeb1b7485c6473b9bfbcd66912e2f4b7b5"
PACKAGE = "ef493befe50b54d2afbc6bb7bc12972581065ba8"
STUDY = "f2c864b226f2d76516770d93de02d986545e5a06"
TOOL = "mendelianrandomization"
DIR = "docs/literature/mendelianrandomization/"
REGISTRY, SCOPE, ROLES = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "STUDY-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/MendelianRandomizationCli.java"
NATIVE = ["mendelian-randomization " + op for op in ("ivw", "egger")]
UPSTREAM = ["mendelian-randomization " + op + "-original" for op in ("ivw", "egger", "median", "mvivw", "mvlasso")]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
GUIDE, NOTICE = "literature/mendelianrandomization/NATIVE.md", "mendelianrandomization-notice"
DETAIL = ("Java fits univariable IVW and ordinary MR-Egger with independent or signed-LD instruments. "
          "The original R adapter also supports median methods and independent-instrument multivariable IVW and Lasso. "
          "The package receives one native family credit.")
NOTES = {
    "P135": "Forearm-fracture IVW, MR-Egger and median analyses. The single-variant BMD result matched in a three-decimal rounding sensitivity. The authors' input precision is unspecified. Multi-variant candidate counts differ. Table 21 used LD-aware height/BMI multivariable models except weighted median. The correlated multivariable operation, study inputs, signed LD and outlier sets remain pending. MR-PRESSO is separate.",
    "P177": "Seven released simulation scripts use this package for the IVW comparator. Seeded draws verified the software procedure. The authors' simulation draws and random seeds remain unavailable.",
    "P239": "LD-aware cis-protein IVW. A public APOC3 analysis used two aligned variants and signed LD from 503 European-ancestry reference samples. The study's three APOC3 instruments and original signed LD were unavailable."
}
QUALIFIED = ("Three studies identify applied methods. P135 provides fracture results, P177 provides seven original simulation scripts and P239 describes LD-aware cis-protein IVW. P189 lists the package as a resource and its primary analysis calls TwoSampleMR.")
ACTION = ("Align exposure, outcome and signed LD to the same alleles. Inspect WARNINGS.md for weak instruments, singular LD, undefined standard errors and rounded P values. Restore missing inputs or supply the correct R library for SKIP3. Correct invalid inputs for FAIL2 and rerun in a fresh directory.")

def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def handover(raw):
    blocks = raw.decode().split("\n\n")
    for before, after in (("**404 tool families**", "**405 tool families**"), ("154 native", "155 native"),
                          ("175 missing labels", "174 missing labels"), ("ggplot2/REGISTRY.json", "mendelianrandomization/REGISTRY.json")):
        require(before in blocks[1], "Predecessor handover summary differs: " + before)
        blocks[1] = blocks[1].replace(before, after, 1)
    for i, block in enumerate(blocks):
        if block.startswith("**Next implementation priority is MendelianRandomization.**"):
            end = block.index("Establish operations")
            blocks[i] = ("**Next feasible human omics priority is Peakachu (P003).** Benchmark chromosome-level loop calls from human H1 or HFFc6 contact maps against the authors' released loops and code. "
                         "[Published study](https://doi.org/10.1038/s41586-025-09890-3) · [Loop calls](https://doi.org/10.5281/zenodo.17451616) · [Analysis code](https://doi.org/10.5281/zenodo.17456776). "
                         "BCLConvert (three studies) needs an eligible run folder, sample sheet and authorized runtime. Revvity Harmony (three) needs the instrument software, images and measurement settings. " + block[end:])
            break
    else:
        raise ValueError("Predecessor handover queue differs")
    info = [DETAIL + " [Native commands](mendelianrandomization/NATIVE.md) · [Original R commands](mendelianrandomization/ORIGINAL.md)",
            QUALIFIED + " P135 Table 21’s correlated height/BMI multivariable workflow remains open. It requires the study instruments, LD matrix and outlier selections to reproduce the reported models. [Paper roles](mendelianrandomization/PAPERS.md) · [P239 public comparison](mendelianrandomization/P239.md)",
            ACTION + " [Controls across three R package releases](mendelianrandomization/NATIVE-COMPARISON.json)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()

def evidence(study):
    require(study is not None and len(study) == 40, "Supply the full published scientific commit")
    build_raw = raw_git(PACKAGE, DIR + "BUILD.json")
    build = json.loads(build_raw)
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 19 and
            len(build["packaged_entry_checks"]) == 15, "Packaged test scope changed")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Packaged source differs: " + path)
    hashes = {}
    def report(name):
        raw = raw_git(study, DIR + name)
        hashes[name] = sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw

    roles = report("STUDY-ROLES.json")
    require(roles["direct_uses"] == 3 and roles["excluded_resource_mentions"] == 1, "Study attribution changed")
    documents = ("NATIVE.md", "ORIGINAL.md", "PAPERS.md", "P239.md", "STUDY-P135-COVERAGE.tsv",
                 "STUDY-P135-FITS.tsv", "STUDY-P135-WORKBOOK.tsv", "STUDY-P177-DRAWS.tsv", "STUDY-P177-PUBLISHED.tsv")
    document_bytes = {path: report(path) for path in documents}
    def table(name):
        return list(csv.DictReader(document_bytes[name].decode().splitlines(), delimiter="\t"))
    coverage = {r["panel"]: r for r in table("STUDY-P135-COVERAGE.tsv")}
    require([(int(coverage[key]["qualified"]), int(coverage[key]["paper_instruments"])) for key in ("FN", "LS", "eBMD")] ==
            [(43, 47), (36, 45), (444, 458)], "Fracture candidate counts changed")
    draw_rows = table("STUDY-P177-DRAWS.tsv")
    require(len(draw_rows) == 193 and len({r["source"] for r in draw_rows}) == 7 and
            len(table("STUDY-P177-PUBLISHED.tsv")) == 46, "Original P177 simulation scope changed")
    check = report("NATIVE-COMPARISON.json")
    require(check["status"] == "PASS" and check["jar_sha256"] == jar and check["scenarios"] == 61 and
            set(check["versions"]) == {"0.7.0","0.9.0","0.10.0"}, "Native comparison changed")
    layers = [case for v in check["versions"].values() for case in v["checks"].values()]
    require(len(layers) == 183 and sum(r["rows"] for r in layers) == 204 and
            sum(r["checked_fields"] for r in layers) == 1986 and sum(r["undefined"] for r in layers) == 168 and
            max(r["max_scaled_difference"] for r in layers) < 3e-15, "Native field or missing-value checks changed")
    upstream = report("ORIGINAL-QUALIFICATION.json")
    counts = upstream["totals"]
    require(set(upstream["runs"]) == {"linux-070","linux-090","linux-0100","windows-070"} and
            all(r["jar_sha256"] == jar and r["cases_checked"] == 16 for r in upstream["runs"].values()) and
            (counts["direct_to_packaged_fits"],counts["estimate_rows"],counts["complete_s4_slot_comparisons"],
             counts["singular_fail2_cases"],counts["missing_runtime_skip3_cases"]) == (64,108,1004,4,4),
            "Original editions, slots or negative controls differ")
    historical = report("ORIGINAL-PAPER-R.json")
    require((historical["study_R_additional_fits"], historical["study_R_effect_rows"],
             historical["study_R_complete_s4_slot_comparisons"], historical["study_R_singular_fail2"],
             historical["study_R_missing_runtime_skip3"]) == (32, 54, 502, 2, 2),
            "Study interpreter comparisons changed")
    tested = report("STUDY-PACKAGE.json")
    cases = tested["comparisons"]
    require(tested["status"] == "PASS" and tested["jar_sha256"] == jar and len(cases) == 42 and
            sum(c["rows"] for c in cases) == 48 and sum(c["checked_fields"] for c in cases) == 212 and
            tested["study_fit_counts"]["simulation_source_panel"] == 7 and
            tested["study_fit_counts"]["published_p177_seeds_recovered"] == 0, "Study-package comparison changed")
    historical_study = report("STUDY-HISTORICAL.json")
    require(historical_study["status"] == "PASS" and historical_study["jar_sha256"] == jar and
            len(historical_study["package_comparisons"]) == 42 and historical_study["simulation_draws"] == 193 and
            historical_study["baseline_draws_sha256"] == historical_study["historical_draws_sha256"] and
            all(v["max_absolute_difference"] == 0 for v in historical_study["simulation_R_version_comparison"].values()),
            "Study-era R simulations and package checks differ")
    cis = report("P239-PUBLIC.json")
    require(cis["status"] == "PASS" and cis["phase3_EUR_n"] == 503 and cis["numeric_comparisons"] == 68 and
            set(cis["aligned_variants"]) == {"rs45611741", "rs964184"} and
            cis["dosage_r"] < 0 and cis["paper_replication"].startswith("SKIPPED"), "Public P239 signed-LD qualification changed")
    study_refs = report("STUDY-REFERENCES.json")
    require(study_refs["complete_exact_generation_readback"] and len(study_refs["members"]) == 3, "Study reference recovery differs")
    cis_refs = report("P239-REFERENCES.json")
    require(cis_refs["complete_exact_generation_readback"] and len(cis_refs["members"]) == 6 and
            all(m["full_generation_readback"] and m["restore"][3] == m["uri"] + "#" + str(m["generation"]) and len(m["sha256"]) == 64
                for m in cis_refs["members"]), "P239 references lack six complete exact-generation readbacks")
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
            provider["current_coverage"]=="missing","Predecessor MR census changed")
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
                source_roles_reviewed=3,paper_role_coverage=notes,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,mendelianrandomization_scope=SCOPE,implementation_status_counts=dict(counts))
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
    def strip_mr(rows):
        return [dict(r,tools=[u for u in r["tools"] if u["tool_id"]!=TOOL]) for r in rows]
    require(strip_mr(papers)==strip_mr(original_papers),"Unrelated paper content changed")
    require(next(r for r in papers if r["paper_id"]=="P181")==next(r for r in original_papers if r["paper_id"]=="P181"),
            "P181 must remain intact")
    excluded = [r["paper"] for r in roles["rows"] if r["source_disposition"] != "named_operation"]
    require(excluded == ["P189"] and not any(p["paper_id"] == "P189" and any(u["tool_id"] == TOOL for u in p["tools"]) for p in papers),
            "Resource-only P189 acquired an applied use")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=sorted(observed),
                 new_observations=0, direct_uses=3, resource_only_uncredited=excluded,
                 paper_notes=notes, implementation_scope=DETAIL, required_actions=ACTION, covered_families=[TOOL],
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    headline="250 papers · 600 named tools · 405 validated families (155 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 174 missing labels"
    notice=("MendelianRandomization for human GWAS summary associations",headline,DETAIL+" "+QUALIFIED,ACTION,GUIDE,NOTICE,previous.NOTICE)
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
