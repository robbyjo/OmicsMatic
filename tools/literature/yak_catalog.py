"""Qualify Yak counting and trio-based assembly accuracy on the two applied uses in the frozen paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import snapatac_legacy_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "246870865ebf33dce4eebc503c5c378f5f7b8702"
DIR = "docs/literature/yak/"
SOURCE, SCOPE, REGISTRY = [DIR + s for s in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE, ENTRY = "literature/yak/WORKFLOW.md", "src/main/java/org/jlinalg/cli/YakCli.java"
NOTICE, TOOL = "yak-phasing-notice", "yak"
NATIVE = ["yak count", "yak trioeval"]
UPSTREAM = ["yak count-original", "yak trioeval-original"]
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ["BUILD.json", "RUNTIME.json", "REFERENCES.json", "SOURCE-ROLES.json", "ORIGINAL-COMPARISON.json",
            "STUDY-REFERENCES.json", "STUDY-COMPARISON.json"]
DETAIL = ("Native Java counts canonical k-mers into interoperable Yak databases and evaluates assembly phasing using "
          "parent-specific k-mer streaks. Reports include per-contig parental votes and transitions, optional fragment and "
          "switch locations, and aggregate switch and Hamming error counts and denominators. The original-command adapters "
          "run a supplied Yak executable.")
ACTION = ("SKIP3 indicates a missing input or original executable. Provide both parental databases, the assembly and a supported upstream "
          "binary for the original commands. For FAIL2, check the k-mer lengths, database format and counters, then retry in a new output "
          "directory. A zero switch or Hamming denominator gives an undefined rate; inspect informative votes before interpreting it.")
STUDY_NOTE = ("P164 built parental k-mer databases for Hifiasm and assessed haplotype-switch and Hamming errors. P235 supplied parental k-mer databases to hifiasm "
              "for three trios. The study comparisons covered two mouse strain reference-chromosome databases, two final mouse chromosome reports and six human parental read subsets. The historical pre-curation mouse error rates could not be recomputed.")
PAPER_NOTES = {
    "P164": "The study built parental spectra from strain-specific short reads with Yak r66 and used trioeval to assess haplotype separation. Validation compared reference-chromosome spectra and final chromosome reports. The authors reported rates for earlier draft assemblies.",
    "P235": "Yak supplied parental short-read k-mer databases for three HGSVC trios. Hifiasm performed parental phasing. Validation compared six parental read subsets and a regional child assembly at both source tags. The historical Yak command and settings were unreported."
}
METHODS = {
    "P164": ("Generated parental k-mer databases from strain-specific Illumina reads for Hifiasm with Yak v0.1-r66-dirty. "
             "Used its trioeval command to estimate switch and Hamming errors in the phased assemblies.",
             "Parental k-mer counting and haplotype separation error evaluation"),
    "P235": ("Built paternal and maternal k-mer databases from parental short reads with Yak v0.1 in three HGSVC trios. "
             "Hifiasm used those databases for contig phasing in each child's assembly.",
             "Parental k-mer database construction for assembly phasing")
}
GTEX = "https://github.com/broadinstitute/gtex-pipeline/blob/728ea22d24361cf659e10dd0ff71e2faecbeab03/"
PRIORITY = ("**Prioritize the GTEx RNA-seq and QTL pipelines next.** P157 adapted the GTEx workflow for human blood eQTLs and "
            "changed sample and splicing filters. P182 used the GTEx RSEM aggregation method for gene counts from osteoarthritis cartilage. "
            "Start with the Broad aggregation and expression-preparation scripts. Compare sample and feature order, aggregation units, retained "
            "genes and normalized phenotypes with the original programs on public expression data. Check each study’s modified settings before "
            "attributing a result to the GTEx pipeline. The Broad repository uses the BSD three-clause license. MaxQuant remains skipped pending "
            "a licensed archive. [P157](https://doi.org/10.1038/s41588-024-01896-3) · [P182](https://doi.org/10.1016/j.ajhg.2024.10.019) · "
            "[RSEM aggregation](" + GTEX + "rnaseq/src/aggregate_rsem_results.py) · [QTL expression preparation](" + GTEX + "qtl/src/eqtl_prepare_expression.py) · "
            "[Broad license](" + GTEX + "LICENSE.txt)")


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
    from yak.study_sources import audit
    verify_fixed_cohort(ROOT, ROOT / DATA, json.loads(baseline(META[0])))
    s = audit(cache)
    require(s == read("SOURCE-ROLES.json") and s["articles_checked"] == 250 and set(s["applied"]) == {"P164", "P235"} and not s["other_body_matches"] and not s["reference_matches"],
            "Reconcile both Yak uses against the frozen 250 articles")
    require(s["frozen_catalog_commit"] == SOURCE_COMMIT and baseline(META[0]) == subprocess.check_output(
            ["git", "cat-file", "blob", SOURCE_COMMIT + ":" + META[0]], cwd=ROOT),
            "The code checkpoint and catalog predecessor must preserve the same study records")
    require([v["index"] for v in s["applied"]["P164"]["paragraphs"]] == [33,34] and
            [v["index"] for v in s["applied"]["P235"]["paragraphs"]] == [4] and
            (s["applied"]["P164"]["reported_version"],s["applied"]["P235"]["reported_version"]) == ("v0.1-r66-dirty","v0.1"),
            "Both the database-construction and evaluation source roles, and their historical versions, must be retained")
    return s


REVISIONS = {"r56": "76db8e84c8435dd0aa18c93e06e85bcc0728ba72",
             "r66": "4bdd51dd6e5a765e8eb46721c3cef2a318c170bc"}
VERSIONS = {"r56": "0.1-r56", "r66": "0.1-r66-dirty"}


PRODUCER = "353eed060545eb92a35fda14c8ced6cb33eba368537ae56e865ddbe02b1c940a"
SOURCE_COMMIT = "5ebad7d66fbe7b795692ba8197efbe7a568fae37"


def check_build(build):
    require(build["status"] == "PASS" and build["source_commit"] == SOURCE_COMMIT and build["jar_sha256"] == PRODUCER and
            build["jar_bytes"] == 250455595 and build["github_actions_used"] is False, "Expected the checked native and adapter build")
    require(build["tests"] == {"org.jlinalg.cli.YakDatabaseTest":5, "org.jlinalg.cli.YakTrioEvalTest":5}, "Original stream and phasing regressions missing")
    expected = {"paternal-exact":0, "maternal-bloom":0, "trioeval":0, "zero-information":0, "wide-hash":0, "missing-reads":3,
                "missing-runtime-count":3, "missing-runtime-trioeval":3, "corrupt-database":2, "malformed-fastq":2, "second-pass-requires-bloom":2}
    require({k:r["exit"] for k,r in build["windows_packaged_cases"].items()} == expected
            and build["windows_packaged_cases"]["zero-information"]["status"] == "completed-with-warnings",
            "Expected packaged commands and actionable failure/skip outcomes")
    main = "src/main/java/org/jlinalg/"
    files = [main + "cli/" + n + ".java" for n in ("YakCli", "YakDatabase", "YakKmers", "YakSequences", "YakTrioEval", "JLinAlgCli")]
    files += [main + "assembly/HifiasmYak.java", "src/main/resources/META-INF/licenses/yak.txt"]
    files += ["src/test/java/org/jlinalg/cli/" + n + ".java" for n in ("YakTrioEvalTest", "YakDatabaseTest")]
    return {n: sha(subprocess.check_output(["git", "cat-file", "blob", SOURCE_COMMIT + ":" + n], cwd=ROOT)) for n in files}


def runtime_profiles():
    r = read("RUNTIME.json")
    require(r["status"] == "PASS" and set(r["profiles"]) == set(REVISIONS), "Both historical upstream runtimes are required")
    for key, profile in r["profiles"].items():
        require(profile["commit"] == REVISIONS[key] and profile["version"] == VERSIONS[key] and profile["license"] == "MIT"
                and profile["binary_bytes"] > 0 and len(profile["binary_sha256"]) == len(profile["source_archive_sha256"]) == 64,
                "Original archived Yak version or scientific executable mismatch for " + key)
    require(r["profiles"]["r56"]["all_historical_source_files_identical_to_license_commit"] and
            r["profiles"]["r56"]["license_source_revision"] == "06342d9113675b7a2c84d911275ae5aa7b78bb6b",
            "The r56 source files require the verified license-only successor")
    return {key:{"version":v["version"], "source_commit":v["commit"], "binary_sha256":v["binary_sha256"]} for key,v in r["profiles"].items()}


def verify_references(rows):
    require(rows and len({r["uri"] for r in rows}) == len(rows), "Missing or duplicate reference objects")
    for r in rows:
        require(r["full_generation_readback_verified"] and int(r["bytes"]) > 0 and len(r["sha256"]) == 64
                and str(r["generation"]).isdigit() and r["uri"] + "#" + str(r["generation"]) in r["restore"],
                "Source reference lacks its immutable generation and complete readback")


def original_comparison(record, producer):
    require(record["status"] == "PASS" and record["producer_sha256"] == producer and record["producer_bytes"] > 0,
            "The original comparisons must use the same verified binary")
    counts = record["count_cases"]
    expected = {"bio-pat", "bio-mat"} | {
        v + "-" + label for v in ("r56", "r66") for label in ("exact-pat", "exact-mat", "bloom", "recount")
    } | {"r66-k" + str(k) + "-" + side for k in (32, 51, 63) for side in ("pat", "mat")}
    require(len(counts) == len(expected) and {v["id"] for v in counts} == expected and
            all(v["all_keys_and_counts_equal"] and v["prefix_bits"] == 10 and v["stored_counter_bits"] == 10
                and v["observations"] >= v["distinct"] > 0 for v in counts),
            "Original and Java parental count tables must match in both directions")
    require({v["original_version"] for v in counts} == {"r56", "r66"} and
            {v["k"] for v in counts} >= {21, 31, 32, 51, 63} and {v["explicit_recount"] for v in counts} == {True, False}
            and any(v["saturated"] > 0 for v in counts), "Counting, threshold, saturation and long-k checks are incomplete")
    cases = record["trioeval_cases"]
    scenarios = {"human-default", "human-errors", "human-filtered", "mixed", "zero", "single", "streak", "uncalled", "long-k32", "long-k51", "long-k63"}
    origins = {"direct", "native", "adapter"}
    require(len(cases) == len(scenarios)*len(origins) and {(v["id"],v["database_origin"]) for v in cases} == {
            (name,origin) for name in scenarios for origin in origins}, "Missing a complete original/interoperable database comparison")
    for c in cases:
        require(c["direct_complete_report_equal"] and c["adapter_complete_report_equal"] and c["native_complete_report_equal"] and
                set(c["original_totals"]) == {"W","H","N"} and c["records_by_type"]["S"] > 0, "Incomplete original result for " + c["id"])
        if c["id"] == "zero":
            require(all(v == [0, 0, "-nan"] for v in c["original_totals"].values()), "Original zero-evidence rates must be retained")
        if c["id"] == "single":
            require(c["original_totals"]["N"] == [1,0,"0.000000"] and c["original_totals"]["W"] == c["original_totals"]["H"] == [0,0,"-nan"],
                    "Single-parent vote must count in N only")
    human = [v for v in cases if v["id"].startswith("human-")]
    require(all(c["native_byte_identical"] and c["adapter_byte_identical"] for c in cases) and
            sum(c["records_by_type"]["S"] for c in cases) == 114 and len(human) == 9 and
            all(c["independent_parental_majority"]["concordant"] == 2 for c in human),
            "Each complete r66 report and every published haplotig majority must match the original controls")
    bio = record["human_control"]
    require(bio["independent_public_source"] and len(bio["parent_inputs"]) == 2 and len(bio["child_contigs"]) >= 2
            and len({c["haplotype"] for c in bio["child_contigs"]}) == 2,
            "The independent phased human trio example must contain both parents and both child assemblies")
    return {"identical_qualified_databases": len(counts), "original_versions": sorted(VERSIONS.values()),
            "complete_report_comparisons": len(cases), "assembly_scenarios": len(scenarios), "database_origins": sorted(origins),
            "native_reports_byte_identical": sum(c["native_byte_identical"] for c in cases),
            "adapter_reports_byte_identical": sum(c["adapter_byte_identical"] for c in cases),
            "human_count_rows": {v["id"]:{"distinct":v["distinct"],"observations":v["observations"]} for v in counts if v["id"].startswith("bio-")}}


def check_studies(s):
    require(s["status"] == "PASS" and s["jar_sha256"] == PRODUCER, "Missing the examined paper data on the verified producer")
    m, h = s["P164"], s["P235"]
    require((m["databases_compared"], m["byte_identical_trio_reports"], m["paper_rate_cells"]) == (2,2,28)
            and m["historical_rates_recomputed"] is False and m["distinct_counts_compared"] == 107627659, "Mouse assembly validation or limitations changed")
    require((h["parental_databases_compared"], h["n50_matches"], h["hifiasm_source_tags_compared"]) == (6,6,2)
            and h["complete_gfa_tables_equal"] and h["complete_count_maps_equal"] and h["distinct_counts_compared"] == 2699491
            and h["historical_whole_genome_phasing_recomputed"] is False, "Human trio databases or original Hifiasm consumption checks changed")
    return {"P164": {"source_strain_reference_chromosome_databases_compared":2, "final_assembly_trio_report_comparisons":2,
                     "distinct_counts_compared":m["distinct_counts_compared"], "published_rate_cells_checked":28, "historical_draft_rates_recomputed":False},
            "P235": {"parental_database_comparisons":6, "published_haplotype_n50_values_matched":6,
                     "distinct_counts_compared":h["distinct_counts_compared"], "hifiasm_source_tags_compared":2,
                     "hifiasm_native_vs_original_database_all_products_equal":True, "historical_whole_genome_phasing_recomputed":False}}


def qualify():
    build = read("BUILD.json")
    sources = check_build(build)
    profiles = runtime_profiles()
    comparisons = original_comparison(read("ORIGINAL-COMPARISON.json"), PRODUCER)
    studies = check_studies(read("STUDY-COMPARISON.json"))
    refs, study_refs = read("REFERENCES.json"), read("STUDY-REFERENCES.json")
    require(refs["status"] == "PASS" and len(refs["objects"]) == 11 and len(study_refs["objects"]) == 16,
            "Expected all original and study reference objects")
    for rows in (refs["objects"], study_refs["objects"]):
        verify_references(rows)
    require(study_refs["total_bytes"] == sum(r["bytes"] for r in study_refs["objects"]), "Published study-reference sizes disagree")
    require(all((ROOT / DIR / n).is_file() for n in ("PAPERS.md", "WORKFLOW.md", "ORIGINAL.md")), "Missing study or original workflow guide")
    return dict(jar_sha256=PRODUCER, jar_bytes=build["jar_bytes"], source_commit=SOURCE_COMMIT, source_sha256=sources,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, runtime_profiles=profiles,
                original_scopes=comparisons, paper_comparisons=studies, reference_objects=11, study_reference_objects=16,
                evidence_sha256={n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize Yak parental k-mer analysis next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + STUDY_NOTE + " " + ACTION + " [Commands](yak/WORKFLOW.md) · [Study evidence](yak/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith(old_priority))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["applied"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior Yak labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {p["sha256"] for p in role["paragraphs"]}, "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_comparison=DIR + "ORIGINAL-COMPARISON.json", study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=METHODS[pid][0], analysis_role=METHODS[pid][1], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, yak_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_yak(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_yak(papers) == without_yak(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("Yak parental k-mer counting and phasing accuracy", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public Yak evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources and two Yak uses across all 250 original study sources.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
