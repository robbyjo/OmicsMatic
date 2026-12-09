"""Qualify the classic GERMLINE 1.5.3 identity-by-descent caller in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import germline2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
frozen = prior.frozen
BASE = "db2ebdcef3afed0b7b50e43012e4a1e5c6bb5f36"
PACKAGE = "99ff22f52999ebcf797d5e727276231662f889e6"
STUDY = "044a81e2fa3276fcad4c78bb171dd4f548417816"
TOOL = "germline-ibd"
DIR = "docs/literature/" + TOOL + "/"
SCRIPTS = "tools/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = "germline-ibd-notice"
ENTRY = "src/main/java/org/jlinalg/cli/ClassicGermlineCli.java"
NATIVE = [TOOL + " call"]
UPSTREAM = [TOOL + " original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P078"]
METHOD_DIGEST = "65edb6690f68e550390918924928311a3d973fbbfe4ae04f9394a6ace79dbb75"
ARCHIVE = "fd54d81ddcf2c20a5ad1741d8ccd87c23b440070b2dbff13fee2b7bd4b873378"
DETAIL = ("Native Java finds pairs of phased individuals sharing long segments with classic GERMLINE 1.5.3. "
          "It supports exact slice seeds, haplotype and genotype extension, and separate-haplotype calling. "
          "The original adapter runs the authors' archived binary on phased PLINK PED and MAP files.")
ACTION = ("Check phase, marker order, cM or MB units, terminal padding and last-slice homozygosity flags. "
          "For SKIP3, restore the indicated file or install the original executable. For FAIL2, correct the listed "
          "alleles, MAP or parameters and retry with a fresh output directory.")
RESULTS = ("The release example contained 55 reported segments. Native and original callers agreed on all 15 fields for 2,217 release fixture rows and 970 ancient Hazleton panel rows. "
           "P078 reported zero inter-individual calls among four downsampled Afanasievo individuals. "
           "Its phased replicates and full argument grid were unavailable for a historical replay.")
NOTES = {"P078": "Supplementary Note 10 describes testing classic GERMLINE 1.5.3 with genotype extension, "
         "and up to ten homozygous and heterozygous mismatches per slice. GERMLINE2 was assessed separately."}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old, new in (("**392 tool families**", "**393 tool families**"), ("144 native Java", "145 native Java"),
                     ("182 missing labels", "181 missing labels"), ("germline2/REGISTRY.json", TOOL + "/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Previous handover census differs")
        pieces[1] = pieces[1].replace(old, new)
    queue, = [p for p in pieces if p.startswith("**Next human genetics priority is classic GERMLINE (P078).**")]
    pieces.remove(queue)
    eta, = [p for p in pieces if p.startswith("**Estimated time for the remaining 182")]
    pieces[pieces.index(eta)] = eta.replace("182", "181").replace("170 occur in one paper", "169 occur in one paper")
    next_tool = ("**Next human genetics priority is aREA and VIPER activity inference in P134.** Review the "
                 "pancreatic cancer study's aREA and VIPER analyses, then the distinct metaVIPER and ARACNe roles. "
                 "Qualify each named operation using its own source and outputs.")
    intro = [DETAIL + " [Commands](" + TOOL + "/README.md)", RESULTS + " [Study evidence](" + TOOL + "/PAPERS.md)", ACTION, next_tool]
    return "\n\n".join(pieces[:2] + intro + pieces[2:]).encode()


def qualify_package():
    evidence = {}
    def report(name):
        data = frozen(PACKAGE, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data
    build = report("BUILD.json")
    report("NATIVE.md")
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 12
            and build["focused_tests"] == {"org.jlinalg.cli.ClassicGermlineNativeTest": 8,
                                          "org.jlinalg.cli.ClassicGermlineOriginalTest": 4}
            and build["jar_sha256"] == "5c6bfc07fec233ebd2228c395a7783fd4b8eb30832e10d55b3bece61f081151c"
            and build["public_commands"] == COMMANDS, "Packaged commands, digest or regression results differ")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Tested source differs: " + path)
    return dict(evidence_commit=PACKAGE, evidence_sha256=evidence, package_sha256=build["jar_sha256"],
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def qualify_study(jar):
    evidence = {}

    def report(name):
        data = frozen(STUDY, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data

    for name in ("PAPERS.md", "ORIGINAL.md", "CEU.md", "README.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["screened"] == 250 and roles["direct"] == IDS,
            "Whole-corpus classic GERMLINE audit differs")
    binary = "e916edb0150c7fbabf197d2ab0da4b97e20e5dfc66076836a706ee2a8bebc7e0"
    original_refs = report("ORIGINAL-REFERENCES.json")
    objects = original_refs["objects"]
    require(original_refs["release"] == "1.5.3" and len(objects) == 3 and
            all(r["full_generation_readback"] and r["archive_sha256"] == ARCHIVE and
                int(r["generation"]) > 0 and r["bytes"] > 0 for r in objects.values()),
            "Archived release fixture generation verification differs")
    original = report("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["jar_sha256"] == jar and
            original["archive_sha256"] == ARCHIVE and original["g1_sha256"] == binary and
            {name: r["sha256"] for name, r in objects.items()} == original["reference_sha256"],
            "Original executable, package or fixture differs")
    profiles = original["profiles"]
    require(len(profiles) == 10 and profiles["none"]["segments"] == 0 and profiles["published"]["segments"] == 55
            and sum(r["segments"] for r in profiles.values()) == 2217
            and profiles["published"]["direct_sha256"] == objects["expected.match"]["sha256"], "Release example differs")
    for name, q in profiles.items():
        require(q["direct_exit"] == 1 and q["original"]["sha256"] == q["direct_sha256"] and
                all(q[k]["rows"] == q["segments"] and q[k]["all_15_fields_equal"] for k in ("call","original")),
                "Classic release profile differs: " + name)
    ceu = report("CEU-COMPARISON.json")
    require(ceu["status"] == "PASS" and ceu["package_sha256"] == jar and ceu["original_sha256"] == binary
            and len(ceu["comparisons"]) == 40, "Discordance comparison profiles differ")
    for name, digest in ceu["scripts"].items():
        require(sha(frozen(STUDY, SCRIPTS + name)) == digest, "Discordance verifier differs: " + name)
    require(ceu["inputs"]["markers"] == 20115 and ceu["inputs"]["known_copied_tract"]["markers"] == 6720
            and sum(q["direct"]["rows"] for q in ceu["comparisons"].values()) == 506, "Discordance panel or row totals differ")
    for name, engines in ceu["comparisons"].items():
        require(set(engines) == {"direct", "call", "original"} and engines["original"]["sha256"] == engines["direct"]["sha256"],
                "Direct release and adapter bytes differ for " + name)
        target = {k:v for k,v in engines["direct"].items() if k != "sha256"}
        require(all({k:v for k,v in result.items() if k != "sha256"} == target for result in engines.values())
                and target["max_cm_rounding_residual"] < 0.00052, "Discordance diagnostics differ for " + name)
    for profile, expected in {"heterozygous2_haplotype-exact":0, "heterozygous2_genotype-exact":1,
            "opposing2_genotype-two":1, "opposing10_genotype-two":0, "opposing10_genotype-ten-both":1,
            "opposing11_genotype-ten-both":0}.items():
        require(ceu["comparisons"][profile]["call"]["copied_tract"]["8"]["fraction"] == expected,
                "Genotype discordance threshold response differs for " + profile)
    inputs = report("STUDY-INPUTS.json")
    markers = {k:r["markers"] for k,r in inputs["profiles"].items()}
    require(markers == {"chr3-target":76636,"chr3-high-info":102890,"chr20-target":28714,"chr20-high-info":4737}
            and len(inputs["people"]) == 6, "Hazleton projections differ")
    study = report("STUDY-COMPARISON.json")
    require(study["status"] == "PASS" and study["jar_sha256"] == jar and study["direct_executions"] == 20
            and study["input_manifest_sha256"] == evidence["STUDY-INPUTS.json"] and study["g1_sha256"] == binary
            and study["packaged_executions"] == 40 and sum(r["rows"] for r in study["runs"]) == 970,
            "Ancient panel comparison differs")
    for r in study["runs"]:
        require(r["differences"] == {"original":{"missing":0,"extra":0},"call":{"missing":0,"extra":0}},
                "Ancient data comparison differs for " + r["profile"] + "/" + r["setting"])
    refs = report("STUDY-REFERENCES.json")
    require(len(refs["objects"]) == 10 and all(r["full_generation_readback_verified"] and r["classic_study_readback"]
            and int(r["generation"]) > 0 and r["bytes"] > 0 for r in refs["objects"]), "Ancient study references differ")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=jar), roles


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = qualify_package()
    record["study_evidence"], roles = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/germline-ibd/source_roles.py"))["audit"]
    require(json.loads(json.dumps(audit(cache))) == roles, "Full text role review differs from the published source audit")
    role = roles["papers"]["P078"]
    require(role["primary"]["sha256"] == METHOD_DIGEST and role["reported_version"] == "1.5.3"
            and role["distinct_comparator"] == {"tool_id":"germline2","reported_version":"1.0"}
            and role["reference_segments"] == 134 and role["exact_run_grid"] is None
            and role["released_phased_replicates"] is None, "Paper attribution differs")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior classic GERMLINE coverage differs")
    successor, = [t for t in tools if t["id"] == "germline2"]
    require(successor["implementation_status"] == STATUS and successor["papers"] == IDS,
            "Distinct GERMLINE2 attribution or coverage differs")
    methods = {}
    for pid in IDS:
        paper, = [p for p in papers if p["paper_id"] == pid]
        use, = [t for t in paper["tools"] if t["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        source = roles["papers"][pid]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == source["primary"]["sha256"],
                "Reviewed passage differs for " + pid)
        for row in (use, review):
            previous = row.get("source_role_qualification", {})
            require(previous.get("record") == "docs/literature/ancibd/SOURCE-ROLES.json", "Prior source attribution differs")
            row.update(implementation_scope_note=NOTES[pid], source_role_qualification=dict(
                previous, record=SOURCE, previous_record=previous["record"], reported_version=source["reported_version"],
                source_release=source["reported_version"], source_archive_sha256=ARCHIVE, distinct_comparator=source["distinct_comparator"]))
        methods[pid] = {"use_summary": use["use_summary"], "primary": source["primary"]}
    for row in (provider, item):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    item["previous_source_role_qualification"] = item["source_role_qualification"]
    item.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM,
                current_qualification=SCOPE, public_CLI_available=True, project_adapter_available=True,
                canonical_adapter_available=True, global_CLI_dispatch_available=True, current_documentation="docs/" + GUIDE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:169, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, germline_ibd_scope=SCOPE, implementation_status_counts=dict(counts))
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
    notice = ("Classic GERMLINE identity-by-descent segment calls", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
