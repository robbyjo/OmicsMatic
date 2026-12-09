"""Promote the source-reviewed human regional LDheatmap operations in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import contammix_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "665487892cae251378737cdb6f87a67f9208c080"
PACKAGE = "10a2228d94ecc6a108541f41e965efcd7aa3b72f"
STUDY = "c4af04a2daeb59800725f3f9402796aa02c5b1d1"
TOOL = "ldheatmap"
DIR = "docs/literature/ldheatmap/"
SCRIPTS = "tools/literature/ldheatmap/"
GUIDE = "literature/ldheatmap/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ORIGINAL_ROLES = "docs/literature/gviz/SOURCE-ROLES.json"
NOTICE = "ldheatmap-notice"
ENTRY = "src/main/java/org/jlinalg/cli/LdHeatmapCli.java"
NATIVE = ["ldheatmap plot", "ldheatmap genotypes"]
UPSTREAM = ["ldheatmap original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P175"]
DETAIL = ("Native Java draws regional linkage-disequilibrium heatmaps from supplied marker matrices or estimates r² and |D′| "
          "from unphased biallelic hard calls using the genetics genotype-likelihood convention. The original adapter runs the LDheatmap R package.")
ACTION = ("For SKIP3, restore the requested inputs or install the original R dependencies. For FAIL2, check square-matrix labels, "
          "marker order, hard-call encoding and physical positions. Supply known positions to replace assumed 1 kb spacing. "
          "Exclude genotype pairs with zero jointly called samples. Specify whether the supplied matrix contains r² or |D′|.")
RESULTS = ("The Taiwan Biobank study released eight square matrices for BRCA1, BRCA2 and MLH1. Their upper triangles contain 314,324 finite "
           "r² values and 130 missing entries. Java and R agreed on all 314,454 displayed cells and 1,537 physical map connectors. On two public HapMap examples, all 366 native r² and |D′| values matched the full-precision R export.")
NOTES = {"P175": "The paper used LDheatmap in R for pairwise r² of selected variants. Its eight released square matrices retain marker order, including markers at tied positions. The figure reconstruction uses released LD and map coordinates. Individual Taiwan Biobank genotypes and the historical figure palette were unavailable."}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old,new in (("**388 tool families**","**389 tool families**"),("140 native Java","141 native Java"),
                    ("186 missing labels","185 missing labels"),("contammix/REGISTRY.json","ldheatmap/REGISTRY.json")):
        require(pieces[1].count(old)==1,"Previous handover census differs")
        pieces[1]=pieces[1].replace(old,new)
    queue=[s for s in pieces if s.startswith(("**Next genetics-specific priority is LDheatmap",
                                              "**Also queued for human GWAS analysis is LDheatmap"))]
    require(len(queue)==2,"Expected both prior LDheatmap queue entries")
    pieces=[s for s in pieces if s not in queue]
    eta,=[s for s in pieces if s.startswith("**Estimated time for the remaining 186")]
    pieces[pieces.index(eta)]=eta.replace("186","185").replace("174 occur in one paper","173 occur in one paper")
    next_tool=("**Next GWAS priority is the GWAS Catalog summary-statistics harmoniser (P123).** The paper describes aligning nonpalindromic variants "
               "to the reference strand. Its description does not specify a direct harmoniser command. "
               "[Original harmoniser](https://github.com/gwas-catalog/sumstats-harmoniser)")
    intro=[DETAIL+" [Commands](ldheatmap/README.md)",RESULTS+" [Study evidence](ldheatmap/PAPERS.md)",ACTION,next_tool]
    return "\n\n".join(pieces[:2]+intro+pieces[2:]).encode()


def qualify_package():
    evidence={}
    def report(name):
        data=prior.frozen(PACKAGE,DIR+name)
        evidence[name]=sha(data)
        return json.loads(data) if name.endswith(".json") else data
    build=report("BUILD.json")
    report("NATIVE.md")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and build["total_tests"]==11
            and build["focused_tests"]=={"org.jlinalg.cli.LdHeatmapNativeTest":8,"org.jlinalg.cli.LdHeatmapOriginalTest":3}
            and build["public_commands"]==COMMANDS,"Packaged commands or regression results differ")
    for path,digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,path).replace(b"\r\n",b"\n"))==digest,"Tested source differs: "+path)
    return dict(evidence_commit=PACKAGE,evidence_sha256=evidence,package_sha256=build["jar_sha256"],public_commands=COMMANDS,
                native_commands=NATIVE,upstream_commands=UPSTREAM)


def qualify_study(jar):
    evidence={}
    def report(name):
        data=prior.frozen(STUDY,DIR+name)
        evidence[name]=sha(data)
        return json.loads(data) if name.endswith(".json") else data
    for name in ("PAPERS.md","ORIGINAL.md","LIKELIHOOD.md","README.md"):report(name)
    roles=report("SOURCE-ROLES.json")
    require(roles["status"]=="PASS","Full-corpus role screening failed")
    matrices=report("STUDY-MATRICES.json")
    require(matrices["status"]=="PASS" and len(matrices["profiles"])==8 and matrices["unique_upper_pairs"]==314454
            and matrices["finite_upper_pairs"]==314324 and matrices["missing_upper_pairs"]==130
            and sum(v["pairs_matched"] for v in matrices["candidate_submatrices"].values())==175
            and matrices["released_lrt_table_data_rows"]==509816 and matrices["article_reported_array_variants"]==509817,
            "Released P175 matrices, source counts or missing values differ")
    for name,count,flag in [("STUDY-REFERENCES.json",14,"complete_generation_readback"),
                            ("ORIGINAL-REFERENCES.json",4,"complete_readback")]:
        references=report(name)["objects"]
        require(len(references)==count and all(x[flag] and x["generation"] and x["bytes"]>0 and len(x["sha256"])==64 for x in references),
                "Reusable reference evidence differs: "+name)
    source_commit="d65416cb9839252cd8bdcc72e47d465d7736e755"
    original=report("ORIGINAL-COMPARISON.json")
    profiles=original["profiles"]
    require(original["status"]=="PASS" and original["source_commit"]==source_commit and original["jar_sha256"]==jar
            and {(p["population"],p["measure"]) for p in profiles}=={(c,m) for c in ("CEU","CHBJPT") for m in ("r2","dprime")}
            and sum(p["pairs"] for p in profiles)==366
            and all(p["passed"] and p["original_pdf_identical_72dpi_raster"] and p["maximum_original_error"]==0
                    and p["maximum_native_error"]<=5e-16 and p["matching_original_fills"]==p["matching_native_svg_fills"]==p["pairs"]
                    for p in profiles),"Original HapMap calculation, rendering or source version differs")
    likelihood=report("LIKELIHOOD-COMPARISON.json")
    require(likelihood["status"]=="PASS" and likelihood["upstream_commit"]==source_commit and likelihood["java_package_sha256"]==jar,
            "Independent genotype likelihood identity differs")
    for cohort,n in (("CEU",105),("CHBJPT",78)):
        stats=likelihood["cohorts"][cohort]
        require(stats["absolute_dprime_departures_above_one_hundredth"]==(0 if cohort=="CEU" else 13),
                "Low-frequency LD sensitivity differs")
        for measure in ("r2","dprime"):
            match=stats["source_native_agreement"][measure]
            require(match["fields"]==match["within_tolerance"]==n and match["max_absolute_error"]==0,
                    "Full-precision native/original genotype comparison differs")
        for label in ("java_vs_global","original_vs_global"):
            calc=stats[label]
            require(calc["all_complete_case_denominators_match"] and calc["within_joint_frequency_threshold"]==calc["pairs"]==n,
                    "Independent global likelihood or pairwise sample count differs")
    for comparison in (likelihood,original):
        for name,digest in comparison["script_sha256"].items():
            path=("src/main/resources/org/jlinalg/cli/" if name=="ldheatmap-original.R" else SCRIPTS)+name
            require(sha(raw_git(STUDY,path).replace(b"\r\n",b"\n"))==digest,"Comparison script differs: "+name)
    study=report("STUDY-COMPARISON.json")
    require(study["status"]=="PASS" and study["package_sha256"]==jar
            and study["total_pairs"]==study["total_svg_cells"]==314454 and study["total_missing"]==130
            and study["total_finite"]==314324 and study["total_physical_connectors"]==1537
            and set(study["profiles"])==set(matrices["profiles"])
            and all(s["source_numbers_equal"] and s["upstream_grob_and_svg_colors_equal"] and s["all_physical_maps_match"]
                    for s in study["profiles"].values()),"P175 regional LD, palette cells or physical map connectors differ")
    panels=report("STUDY-FIGURES.json")["panels"]
    require(set(panels)=={"Fig. 3A","Fig. S9A","Fig. S9B","Fig. S10A","Fig. S10B"}
            and sum(p["finite_cell_centers"] for p in panels.values())==314149
            and all(p["median_green_low"]>p["median_green_high"] and p["pearson_r2_vs_green"]<0 for p in panels.values()),
            "Published regional panel evidence differs")
    return dict(evidence_commit=STUDY,evidence_sha256=evidence,package_sha256=jar),roles


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = qualify_package()
    record["study_evidence"], roles = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/ldheatmap/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    initial = json.loads(raw_git(BASE, ORIGINAL_ROLES))["roles"][TOOL]
    role = roles["papers"]["P175"]
    require(roles["screened"] == len(papers) == 250 and roles["direct"] == sorted(initial) == IDS
            and role["primary"]["sha256"] == initial["P175"]["primary"]["paragraph_sha256"]
            and role["reported_version"] is None, "Paper attribution differs")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior LDheatmap coverage differs")
    methods = {}
    for pid in IDS:
        paper, = [p for p in papers if p["paper_id"] == pid]
        use, = [t for t in paper["tools"] if t["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        source = roles["papers"][pid]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == source["primary"]["sha256"],
                "Reviewed passage differs for " + pid)
        for row in (use, review):
            row.update(implementation_scope_note=NOTES[pid], source_role_qualification=dict(
                row["source_role_qualification"], record=SOURCE, initial_record=ORIGINAL_ROLES))
        methods[pid] = {"use_summary": use["use_summary"], "primary": source["primary"]}
    for row in (provider, item):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM,
                current_qualification=SCOPE, public_CLI_available=True, project_adapter_available=True,
                canonical_adapter_available=True, global_CLI_dispatch_available=True, current_documentation="docs/" + GUIDE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:173, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, ldheatmap_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    checked = reconcile_named_coverage(tools, registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Updated census differs")
    for rows, key, path in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[path])
        rows_before = old["reviews"] if path == META[7] else old
        require([r for r in rows if r[key] != TOOL] == [r for r in rows_before if r[key] != TOOL], "Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p, tools=[t for t in p["tools"] if t["tool_id"] != TOOL]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper evidence changed")
    record.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=IDS,
                  new_observations=0, missing_labels_by_paper_count=frequencies, implementation_scope=DETAIL,
                  required_actions=ACTION, paper_notes=NOTES, covered_families=[TOOL], qualified_family_credit=1,
                  new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, record, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    census = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("LDheatmap regional linkage disequilibrium", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, methods)], None, notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
