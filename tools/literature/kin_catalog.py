"""Verify public KIN sources and controls, then update one family in the fixed catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import fgbio_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from kin.study_sources import collect
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "cf2aad140e48b7d9da6b669423c3718104d658da"
ORIGINAL = "730066c8d5da174692c5fc66b7a276147e3a705f"
PRODUCER = "6e4c3c9969f57430663b2015e64a391f1f7f3f7842c54937dd5c86b46aac8686"
DIR = "docs/literature/kin/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE, ENTRY, NOTICE = "literature/kin/WORKFLOW.md", "src/main/java/org/jlinalg/cli/KinCli.java", "kin-kinship-notice"
TOOL = "kin"
COMMANDS = ["kin " + name for name in ("prepare", "infer", "summarize", "compare")]
EVIDENCE = ["BUILD.json", "ORIGINAL-COMPARISON.json", "PREPROCESS-COMPARISON.json", "SUMMARY-EDGES.json",
            "VCF-CONTROL.json", "RUNTIME.json", "REFERENCES.json", "STUDY-REFERENCES.json",
            "SOURCE-ROLES.json", "PUBLIC-SUPPLEMENT-COMPARISON.json"]
DETAIL = ("KINgaroo prepares windowed observations from aligned BAMs. KIN fits ten relationship models per pair. "
          "Native Java regenerates relationship and IBD reports from the fitted models and compares published pair tables. "
          "KIN and KINgaroo count as one family.")
ACTION = ("For SKIP3, supply the named input, index or pinned upstream Python environment and retry in a fresh output directory. "
          "For FAIL2, inspect WARNINGS.md and the runtime log. Check for unsupported pairs, tied fits and empty IBD1 windows. "
          "On the upstream simulated pedigree, 44 of 49 listed relationships matched the independent labels. "
          "All 87 unlisted pairs were called unrelated and lacked an independent label.")
PAPER_NOTES = {
    "P025": "The packaged report comparator was checked on eight published KIN tables covering all reads, deaminated reads and contamination settings. The study’s specimen- and individual-level results use different sample definitions. Full historical cohort inference remains unverified.",
    "P071": "The packaged comparator was checked on the published KIN, READ, lcMLkin and ancIBD columns. The 66 rows with KIN calls cover 17 people in an ascertained table of 104 candidate pairs. The original all-pairs cohort inference remains unverified."
}
PRIORITY = ("**Implement plotsr next.** P066 plotted chromosome rearrangements across 22 primary bat autosomes. "
            "P109 used plotsr 1.0.0 with SyRI 1.6.3 to visualize grape haplotype alignments. Start with the MIT-licensed "
            "four-genome Arabidopsis example, its three SyRI tables and released regional figure. Compare chromosome order, synteny blocks, rearrangement classes and coordinates. "
            "Then test each study using its matching assemblies and SyRI results. GISTIC is a further priority for recurrent copy-number "
            "changes in P042 and P089. The GISTIC 2.0.23 standalone release has a separate internal-research agreement. "
            "MaxQuant remains skipped pending a licensed archive. "
            "[plotsr source and examples](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f/example) · "
            "[P066](https://doi.org/10.1038/s41586-026-10932-7) · [P109](https://doi.org/10.1038/s41588-024-01967-5) · "
            "[GISTIC examples](https://broadinstitute.github.io/gistic2/) · "
            "[GISTIC standalone terms](https://github.com/broadinstitute/gistic2/blob/1c7026d74327ea0a450ebf4a3cb5d119976be2cb/support/LICENSE.txt)")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(name):
    return json.loads((ROOT / DIR / name).read_bytes())


def totals():
    n = prior.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)


def source_record(cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, json.loads(baseline(META[0])))
    source = collect(cache)
    require(source == read("SOURCE-ROLES.json") and source["articles_checked"] == 250 and
            set(source["roles"]) == {"P025", "P071"} and set(source["discussion_only"]) == {"P078"},
            "Frozen article set or KIN application/discussion classification changed")
    return source


def check_original():
    build = read("BUILD.json")
    require(build["status"] == "PASS" and build["jar_sha256"] == PRODUCER and build["jar_bytes"] == 250241197,
            "Producer changed")
    require(len(build["sources"]) == 8 and all(sha(baseline(k)) == v for k, v in build["sources"].items()) and
            set(build["focused_junit"]) == {"KinCliTest", "KinReportTest"} and sum(map(len, build["focused_junit"].values())) == 10,
            "Tested KIN source snapshot or regressions differ")
    require({k: v["exit"] for k, v in build["windows_packaged_cases"].items()} == {
        "four public stages": 0, "comparison instructions": 0, "regenerate scientific reports": 0,
        "compare independent pair list": 0, "existing destination": 2, "missing HMM model directory": 3,
        "absent original Python runtime": 3, "bad contamination option": 2}, "Packaged command behavior changed")

    hmm, prep, edges, vcf = [read(n) for n in EVIDENCE[1:5]]
    require(all(r["status"] == "PASS" and r["jar_sha256"] == PRODUCER for r in (hmm, prep, edges)) and
            hmm["commit"] == prep["commit"] == ORIGINAL, "Original comparison used a different implementation")
    for name, expected in {"simulated_pedigree": (17, 136, 220, 2856, 1198160), "bam_chain": (6, 15, 50, 315, 30150)}.items():
        run = hmm[name]
        require(run["models"] == 10 and tuple(run[k] for k in ("targets", "pairs", "windows", "hmm_files",
                "intermediate_values_byte_identical")) == expected, "Incomplete ten-model HMM run")
        for mode in ("packaged_reports", "native_reports"):
            reports = run[mode]
            require(set(reports) == {"relatable_allLikelihoods_fil0.csv", "IBDadded.csv", "KIN_results.csv"} and
                    all(r["rows"] == run["pairs"] and r["all_fields_equal"] for r in reports.values()), "Incomplete original report")
    truth = hmm["pedigree_truth"]
    require((truth["named_pairs"], truth["named_agree"], len(truth["named_disagreements"]),
             truth["unlisted_pairs"], truth["unlisted_reported_unrelated"]) == (49, 44, 5, 87, 87), "Review pedigree discrepancies")
    require(prep["original_inputs_reverified"] and prep["fixture"]["panel_sites"] == 3200 and
            set(prep["direct_vs_packaged"]) == {"prepare", "corrected"} and
            all(c["all_non_bam_outputs_byte_identical"] and c["all_bam_records_checked"] > 0 and
                c["all_bam_index_queries_checked"] > 0 for c in prep["direct_vs_packaged"].values()), "Incomplete preparation control")
    require(vcf["status"] == "PASS" and vcf["producer_sha256"] == PRODUCER and vcf["source_commit"] == ORIGINAL and
            vcf["upstream_and_packaged_outputs"] == sum(vcf["output_checks"].values()) == 71 and vcf["original_divergence"] == 0.125 and
            (vcf["no_clobber_exit"], vcf["missing_vcf_index_exit"]) == (2, 3), "VCF correction or recoverable error checks changed")
    require(set(edges["cases"]) == {"first-only", "mixed", "no-ibd1", "tie", "unsupported"} and
            all(c["all_report_fields_equal_to_observed_original"] for c in edges["cases"].values()), "Original edge behavior differs")
    runtime = read("RUNTIME.json")
    require(runtime["status"] == "PASS" and runtime["commit"] == ORIGINAL and set(runtime["modules"]) == {"KIN", "KINgaroo"} and
            all(m["distribution_version"] == "0.1.0" for m in runtime["modules"].values()), "Verify the original runtime")
    refs = read("REFERENCES.json")["objects"]
    study = read("STUDY-REFERENCES.json")["files"]
    require(refs and len(study) == 5 and all(r["full_generation_readback_verified"] and r["bytes"] > 0 and
            r["uri"] + "#" + r["generation"] in r["restore"] for r in [*refs, *study]), "Original and publisher reference recovery incomplete")


def qualify():
    check_original()
    public = read("PUBLIC-SUPPLEMENT-COMPARISON.json")
    require(public["status"] == "PASS" and public["jar_sha256"] == PRODUCER and public["jar_bytes"] == 250241197, "Public comparator identity differs")
    p, q = public["P025"], public["P071"]
    require((p["source_rows"], p["original_tables"], p["literal_cases"], p["mapped_cases"]) == (328, 8, 8, 2) and
            (q["candidate_rows"], q["nonmissing_kin_rows"], q["targets_with_kin_calls"]) == (104, 66, 17) and
            len(p["cases"]) == 10 and len(q["cases"]) == 3, "Public workbook populations changed")
    cases = p["cases"] + q["cases"]
    require(len({r["comparison"] for r in cases}) == len(cases) and
            sum(r["independently_verified_pair_rows"] for r in cases) == 898 and
            sum(r["independently_verified_field_differences"] for r in cases) == 1137 and
            all(r["matched_pairs"] + r["expected_only"] + r["observed_only"] == r["independently_verified_pair_rows"] for r in cases),
            "Comparison omitted pair or field differences")
    expected = {r["sha256"] for r in read("STUDY-REFERENCES.json")["files"]}
    require(set(public["public_sources"]) == {"P025", "P071"} and all(r["sha256"] in expected for r in public["public_sources"].values()),
            "Publisher workbook identities changed")
    require(all((ROOT / DIR / n).is_file() for n in ("WORKFLOW.md", "PAPERS.md")), "Missing commands or study methods")
    return dict(jar_sha256=PRODUCER, jar_bytes=250241197, upstream_commit=ORIGINAL, public_commands=COMMANDS,
                native_commands=COMMANDS[2:], upstream_commands=COMMANDS[:2], simulated_pedigree={"listed": 49, "matching": 44,
                "unlisted": 87, "unlisted_called_unrelated": 87}, published_workbook_comparisons=len(cases),
                evidence_sha256={n: sha((ROOT / DIR / n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(registry) == 1 and sum(s.startswith("**Implement KIN next.**") for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + ACTION + " [Commands](kin/WORKFLOW.md) · [Study evidence](kin/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith("**Implement KIN next.**"))]).encode()

def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["roles"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing"
            and not any(r["id"].lower() == "kingaroo" for r in inventory + registry), "Prior KIN labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] == role["paragraphs"][0]["sha256"], "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_software_comparison=DIR + "ORIGINAL-COMPARISON.json",
                                 public_workbook_comparison=DIR + "PUBLIC-SUPPLEMENT-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=role["use_summary"], analysis_role=role["analysis_role"], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, kin_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    reconciled = reconcile_named_coverage(inventory, registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Coverage reconciliation or new census differs")
    for rows, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in old if r[key] != TOOL], "Unrelated catalog row changed: " + name)
    def without_kin(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_kin(papers) == without_kin(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("KIN ancient-genome kinship inference and report comparison", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public KIN evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources, two applied KIN roles and one discussion-only article.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
