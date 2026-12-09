"""Qualify GWAS Catalog reference-strand consensus and harmonisation in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import ldheatmap_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
frozen = prior.prior.frozen
BASE = "6f04c3f030d92a28693a664da151f5cc87cf62d0"
PACKAGE = "25f5da6855bdaa5feab0d682a5b9bb0b012b817a"
STUDY = "2ad0f6209084082da6afdfd949e40e0593d4c5e6"
TOOL = "gwas-sumstats-harmoniser"
DIR = "docs/literature/" + TOOL + "/"
SCRIPTS = "tools/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = "gwas-sumstats-harmoniser-notice"
ENTRY = "src/main/java/org/jlinalg/cli/GwasHarmoniserCli.java"
NATIVE = [TOOL + " consensus", TOOL + " harmonise"]
UPSTREAM = [TOOL + " original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P123"]
METHOD_DIGEST = "90b64a02d2146bea471f975bb8f47e10d7f2b2b2b2c0c6fbe7e5813544d57f8f"
DETAIL = ("Native Java calculates cohort reference-strand consensus from matched nonpalindromic variants. "
          "It harmonises effect estimates, confidence intervals and frequencies to the reference VCF ALT allele. "
          "The original adapter runs the pinned v1.1.12 harmoniser on aligned data or invokes its Nextflow workflow.")
ACTION = ("Use one cohort and a forward-strand VCF on the same assembly with matching contigs. Supply a tabix index for "
          "a genome-wide reference. Review unresolved codes and warnings about zero frequencies, zero estimates and incomplete "
          "confidence intervals before meta-analysis. For SKIP3, restore the indicated input or runtime. For FAIL2, correct "
          "the indicated fields, reference or options and retry in a fresh directory.")
RESULTS = ("In four released P123 analyses, 41,700,006 informative nonpalindromic records aligned to the forward reference "
           "among 50,881,151 aggregate rows. All 313 published leads matched the released tables. Separate human genotype controls "
           "from nine multiple sclerosis variants validated 410 strand and effect decisions in each implementation.")
NOTES = {"P123": "The authors followed the GWAS Catalog reference-strand consensus procedure after lifting coordinates to hg19. "
         "They did not give the executable invocation, software version, vote threshold or initial cohort strand counts. "
         "Their public post-meta-analysis tables permit an independent check of the released allele orientations."}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old, new in (("**389 tool families**", "**390 tool families**"), ("141 native Java", "142 native Java"),
                     ("185 missing labels", "184 missing labels"), ("ldheatmap/REGISTRY.json", TOOL + "/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Previous handover census differs")
        pieces[1] = pieces[1].replace(old, new)
    queue, = [s for s in pieces if s.startswith("**Next GWAS priority is the GWAS Catalog summary-statistics harmoniser")]
    pieces.remove(queue)
    eta, = [s for s in pieces if s.startswith("**Estimated time for the remaining 185")]
    pieces[pieces.index(eta)] = eta.replace("185", "184").replace("173 occur in one paper", "172 occur in one paper")
    next_tool = ("**Next priority is MatchIt (P216).** The mosaic loss of Y study used propensity-score matching. "
                 "The open-source R package provides an upstream comparison for the paper's matching design. "
                 "[MatchIt](https://kosukeimai.github.io/MatchIt/)")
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
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 11
            and build["focused_tests"] == {"org.jlinalg.cli.GwasHarmoniserNativeTest": 8,
                                          "org.jlinalg.cli.GwasHarmoniserOriginalTest": 3}
            and build["jar_sha256"] == "a9a38e625a7d1d8362b999138f2eb1c5c6fa88238688682250a107c714454bf3"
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
    for name in ("PAPERS.md", "ORIGINAL.md", "ALLELES.md", "README.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["screened"] == 250 and roles["direct"] == IDS, "Full-corpus source screen differs")
    benchmark = report("ALLELE-COMPARISON.json")
    require(benchmark["status"] == "PASS" and benchmark["package_sha256"] == jar and benchmark["genotyped_sites"] == 9
            and benchmark["script_sha256"] == sha(frozen(STUDY, SCRIPTS + "allele_controls.py").replace(b"\r\n", b"\n"))
            and len(benchmark["comparison_fields"]) == 8 and len(benchmark["paper_tables"]) == 32
            and sum(x["agrees"] for x in benchmark["paper_tables"]) == 9, "Published counts or measured fields differ")
    for engine in ("native", "original"):
        profiles = benchmark["comparisons"][engine]
        require({k: v["consensus_mode"] for k, v in profiles.items()}
                == {"f99": "forward", "f98": "drop", "r99": "reverse", "r98": "drop", "pal_only": "drop"}
                and sum(x["encoding_controls"] for x in profiles.values()) == 410
                and sum(x["admitted"] for x in profiles.values()) == 404
                and all(error <= 2e-14 for x in profiles.values() for error in x["max_absolute_error"].values())
                and {c for x in profiles.values() for c in x["observed_code_counts"]} == {str(i) for i in range(5, 14)},
                "Independent allele encodings or consensus thresholds differ for " + engine)
    allele_refs = report("ALLELE-REFERENCES.json")["records"]
    require(len(allele_refs) == 5 and all(x["generation"] and x["bytes"] > 0 and len(x["sha256"]) == 64 for x in allele_refs),
            "Independent published reference generations differ")
    original_refs = report("ORIGINAL-REFERENCES.json")
    require(original_refs["source_commit"] == "9151eef7e99cba7b30393ba98a2b0781979e3876"
            and all(x["full_readback"] and "#" in x["generation_uri"] and x["bytes"] > 0 and len(x["sha256"]) == 64
                    for x in original_refs["objects"]), "Pinned original reference validation differs")
    require(len(original_refs["objects"]) == 7, "Expected seven original reference files")
    orig = report("ORIGINAL-COMPARISON.json")
    require(orig["jar_sha256"] == jar and orig["original_release"] == "v1.1.12"
            and orig["tabix_recovered_rows"] == 4 and orig["codes"] == {c: 1 for c in ("10", "11", "12", "13")}
            and orig["coordinates"] == {"lo": 2, "rs": 2} and orig["equal_bytes"]
            and orig["equal_metadata_excluding_update_date"] and orig["equal_report_excluding_date"]
            and len(orig["tasks"]) == 10 and all(t[1:] == ["COMPLETED", "0"] for t in orig["tasks"])
            and orig["direct_and_packaged_qc"] == "SUCCESS_HARMONIZATION", "Original Nextflow control differs")
    refs = report("STUDY-REFERENCES.json")
    require(refs["assembly"] == "GRCh37/hg19" and refs["study_version"] == "hum0197.v31.MS-gwas.v1"
            and len(refs["objects"]) == 4 and all(x["complete_generation_readback"] and x["generation"]
            and x["bytes"] > 0 and len(x["sha256"]) == 64 for x in refs["objects"].values()),
            "Genome-wide study reference generations differ")
    pair = report("STUDY-JAPANESE-PAIR.json")
    expected_codes = {"rs2199759": "5", "rs80079921": "10"}
    require(pair["status"] == "PASS" and set(pair["groups"]) == set(expected_codes), "Japanese lead IDs differ")
    for rsid, code in expected_codes.items():
        row = pair["groups"][rsid]
        require(row["native_code"] == row["original_code"] == row["expected_code"] == code
                and row["checked_fields"] == 15 and not row["discrepancies"] and row["reference_rsid"] is None,
                "Japanese Table 1 lead differs: " + rsid)
    scan = report("STUDY-GENOMEWIDE.json")
    compare = report("STUDY-COMPARISON.json")
    # Rows in the released result, informative nonpalindromes, comparison panel, and published leads.
    expected = {"Japanese": (8858017, 6741113, 1235, 2), "European": (9970295, 8285926, 1405, 153),
                "African": (12996649, 10948124, 1160, 2), "CrossPop": (19056190, 15724843, 1408, 156)}
    require(scan["status"] == compare["status"] == "PASS" and compare["jar_sha256"] == jar
            and scan["panel_reference_records"] == 2450
            and set(scan["groups"]) == set(compare["groups"]) == set(expected), "Genome-wide study profiles differ")
    classes, codes = Counter(), Counter()
    released_leads = report("STUDY-LEADS.json")
    require(released_leads["total_matched"] == released_leads["total_published"] == 313, "Lead denominator differs")
    for group, (total, informative, panel_size, leads) in expected.items():
        genome, panel = scan["groups"][group], compare["groups"][group]
        classes.update(genome["classes"])
        codes.update(panel["harmonisation_codes"])
        lead = released_leads["groups"][group]
        require(lead["released_effect_allele_is_published_A2"] == lead["odds_ratio"]["within_tolerance"] == leads
                and lead["ci_limits"]["within_tolerance"] == 2 * leads and not lead["exceptions"]
                and lead["relative_p_difference"]["maximum_difference"] <= (0.0072 if group == "Japanese" else 2e-16),
                "Published effects, confidence limits or P values differ in " + group)
        require(genome["rows"] == sum(genome["classes"].values()) == total
                and genome["informative_nonpalindromic"] == informative and genome["forward_fraction"] == 1
                and genome["lead_table_rows"] == genome["lead_rows_matched"] == leads
                and genome["panel_rows"] == panel["rows"] == sum(panel["panel_classes"].values()) == panel_size
                and not panel["discrepancies"], "Published allele orientation, lead count or panel decisions differ in " + group)
    require(classes == {"forward_keep": 41700006, "palindromic_keep": 7634419, "position_absent": 852715,
                        "alleles_incompatible": 58374, "multiple_compatible": 3745, "non_biallelic_snv": 631892}
            and sum(classes.values()) == 50881151 and compare["total_panel_rows"] == 5208
            and codes == {"10": 1488, "5": 1252, "15": 2468}, "Study denominators differ")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=jar), roles


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = qualify_package()
    record["study_evidence"], roles = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/gwas-sumstats-harmoniser/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    role = roles["papers"]["P123"]
    require(role["primary"]["sha256"] == METHOD_DIGEST and role["reported_version"] is None
            and role["reported_vote_threshold"] is None and role["recorded_pre_harmonization_counts"] is None
            and role["attribution"] == "Method followed; execution and version unspecified", "Paper attribution differs")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior GWAS harmoniser coverage differs")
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
                record=SOURCE, attribution=source["attribution"], reported_version=source["reported_version"],
                reported_vote_threshold=source["reported_vote_threshold"]))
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
    require(frequencies == {1:172, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, gwas_sumstats_harmoniser_scope=SCOPE, implementation_status_counts=dict(counts))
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
    notice = ("GWAS Catalog summary-statistics harmonisation", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
