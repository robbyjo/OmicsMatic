"""Promote the source-reviewed human mitochondrial contamMix operations in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import image_studio_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "ae4094e5ea19ecd71362d0223b03af3589fc49de"
PACKAGE = "04c02151e9172afdfac50e8bdd27d04de1359d3a"
STUDY = "386a5789d6a62e61c7111b1975d1c5ff0049e6d4"
TOOL = "contammix"
DIR = "docs/literature/contammix/"
SCRIPTS = "tools/literature/contammix/"
GUIDE = "literature/contammix/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ORIGINAL_ROLES = "docs/literature/readv2/ADDITIONAL-ROLES.json"
NOTICE = "contammix-notice"
ENTRY = "src/main/java/org/jlinalg/cli/ContamMixCli.java"
NATIVE = ["contammix counts", "contammix estimate"]
UPSTREAM = ["contammix original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P045", "P071"]
DETAIL = ("Native Java compares each mitochondrial read with the aligned sample consensus and candidate genomes, "
          "estimates error at invariant sites, and samples authentic and contaminating read fractions with credible intervals "
          "and convergence diagnostics. The original adapter runs contamMix 1.0-10 or 1.0-11.")
ACTION = ("For SKIP3, restore the mitochondrial SAM/BAM and aligned FASTA panel or saved per-read counts. "
          "For original execution, install the selected compatible R runtime. For FAIL2, check the consensus, contig, "
          "error calibration and read filtering. Inspect WARNINGS.md, informative reads and chain diagnostics "
          "before interpreting a contamination interval. Recover the authors' exact inputs and settings for a historical replay.")
RESULTS = ("The packaged and upstream samplers passed independent posterior checks on three technical profiles each, "
           "including all 360,000 recorded likelihoods. Published tables report 28 P045 estimates and, among 207 P071 rows, "
           "47 original and 172 filtered estimates. Seven public-read controls produced byte-identical count files containing 12,012 read rows. Authenticity and log likelihood agreed within tolerance for all 28,000 paired draws.")
NOTES = {
    "P045": "The authors estimated mitochondrial contamination with contamMix and the Green method. The supplement contains 28 published contamMix estimates. Six specimen-linked public-read controls tested the mitochondrial workflow with reconstructed inputs. Five passed the prespecified upper Gelman cutoff of 1.05. Across those five, the median absolute difference from the published estimates was 0.713 percentage points. Exact historical consensus, panel and settings are needed to reproduce the published estimates.",
    "P071": "The authors compared ancient fragments with consensus and present-day human sequences. Of 207 supplement rows, 47 report original estimates and 172 report filtered estimates. One public mitochondrial read control lacked a verified participant linkage and missed the convergence criterion. Recover that mapping and the original consensus, panel and filtering settings for a historical replay."
}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old, new in (("**387 tool families**", "**388 tool families**"), ("139 native Java", "140 native Java"),
                     ("187 missing labels", "186 missing labels"), ("image-studio/REGISTRY.json", "contammix/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Previous handover census differs: " + old)
        pieces[1] = pieces[1].replace(old, new)
    pending, = [s for s in pieces if s.startswith("**Next genetics-specific priority is ContamMix")]
    pieces.remove(pending)
    eta, = [s for s in pieces if s.startswith("**Estimated time for the remaining 187")]
    pieces[pieces.index(eta)] = (eta.replace("187", "186").replace("1.8–6.3 weeks", "1.8–6.2 weeks")
                                 .replace("7.1 weeks", "7.0 weeks").replace("seven occur in two", "six occur in two"))
    intro = [DETAIL + " [Commands](contammix/README.md)", RESULTS + " [Study evidence](contammix/PAPERS.md)",
             ACTION, "**Next genetics-specific priority is LDheatmap (P175).** The study used the R package to plot pairwise r-squared among selected variants and released matrices for its regional analyses. [Paper evidence](gviz/SOURCE-ROLES.json)"]
    return "\n\n".join(pieces[:2] + intro + pieces[2:]).encode()


def frozen(commit, relative):
    content = raw_git(commit, relative)
    local = (ROOT / relative).read_bytes()
    require(content.replace(b"\r\n", b"\n") == local.replace(b"\r\n", b"\n"), "Frozen evidence differs: " + relative)
    return content

def qualify_package():
    evidence = {}
    def report(name):
        data = raw_git(PACKAGE, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data
    for name in ("README.md", "NATIVE.md", "ORIGINAL.md", "POSTERIOR.md"):
        report(name)
    build, original, posterior, roles = map(report, ("BUILD.json", "ORIGINAL-COMPARISON.json", "POSTERIOR-COMPARISON.json", "SOURCE-ROLES.json"))
    require(all(x["status"] == "PASS" for x in (build, original, posterior, roles)), "Package or upstream checks failed")
    jar = build["jar_sha256"]
    require(build["focused_tests"] == {"org.jlinalg.cli.ContamMixNativeTest": 8, "org.jlinalg.cli.ContamMixOriginalTest": 3}
            and build["total_tests"] == 11 and not build["hosted_actions_used"] and build["perl_counts_match_bytes"]
            and build["compared_trace_rows"] == 128 and max(build["maximum_absolute_difference_against_serial_R"].values()) < 1e-12,
            "Packaged counts, trace or focused-test evidence differs")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Tested code differs: " + path)
    versions = {"1.0-10": "1aaa48d26d3b8382b72c856091f7da4292e04c0f", "1.0-11": "46c2b9c9fa82c2507f2b084f0b37d862a0825f4b"}
    require(set(original["releases"]) == set(versions) and original["precomputed_mn_identical"]
            and original["no_informative_reads_exit_2_without_estimate"], "Original runtime profiles differ")
    for tag, x in original["releases"].items():
        require(x["source_commit"] == versions[tag] and x["counts_byte_identical"] and x["original_print_byte_identical"]
                and x["all_trace_values_equal"] and x["authentic_to_contamination_checked"]
                and x["direct_cli_stdout_matches_method"] == (tag == "1.0-11"), "Original release comparison differs: " + tag)
    require(posterior["engines"]["native"]["jar_sha256"] == jar and posterior["upstream_commit"] == versions["1.0-11"]
            and posterior["private_retention"]["complete_member_readback"], "Independent posterior evidence identity differs")
    for engine in ("native", "upstream-qualified"):
        results = posterior["engines"][engine]
        profiles = results["technical_profiles"]
        require(results["status"] == "PASS" and len(profiles) == 3 and sum(p["likelihoods_checked"] for p in profiles) == 180000
                and all(p["status"] == "PASS" and all(p["posterior_tests_passed"].values())
                        and p["maximum_scaled_log_likelihood_error"] <= posterior["likelihood_tolerance_scaled"]
                        for p in profiles), "Exact posterior or trace checks differ: " + engine)
        for name, digest in results["verifier_sha256"].items():
            require(sha(raw_git(PACKAGE, SCRIPTS + name).replace(b"\r\n", b"\n")) == digest, "Posterior verifier differs: " + name)
    return dict(evidence_commit=PACKAGE, evidence_sha256=evidence, package_sha256=jar, public_commands=COMMANDS,
                native_commands=NATIVE, upstream_commands=UPSTREAM, verified_releases=versions), roles



def qualify_study(jar):
    evidence = {}
    def report(name):
        content = frozen(STUDY, DIR + name)
        evidence[name] = sha(content)
        return json.loads(content) if name.endswith(".json") else content
    report("PAPERS.md")
    report("ORIGINAL.md")
    authors = report("STUDY-AUTHOR-AGGREGATES.json")
    south, shimao = authors["P045"], authors["P071"]
    require(south["all"]["point"]["count"] == 28 and south["all"]["point"]["median_percent"] == 1.5
            and shimao["study_rows"] == 207 and shimao["original"]["point"]["count"] == 47
            and shimao["filtered"]["point"]["count"] == 172 and shimao["paired_rows"] == 12,
            "Published specimen and filtering-stratum denominators differ")
    reference = report("STUDY-REFERENCES.json")
    require(len(reference["objects"]) == 9 and {o["name"] for o in reference["objects"]} == {'aliases.json', 'P045-report.pdf', 'P071-table.xlsx', 'mt311.fa', 'P071-report.pdf', 'P045-notes.pdf', 'P071-notes.pdf', 'rcrs.fasta', 'P045-table.xlsx'} and "complete generation-addressed GCS readbacks" in reference["verification"]
            and all(x["generation"] and x["uri"].startswith("gs://") and x["bytes"] > 0 and len(x["sha256"]) == 64
                    for x in reference["objects"]), "Incomplete study reference identities or readback")
    control = report("P045-ORIGINAL-CONTROL.json")
    require(control["status"] == "PASS" and control["paper"] == "P045" and control["release"] == "1.0-11"
            and control["inputs"] == dict(sample_consensus_plus_comparison_genomes=312, min_mapq=30, min_baseq=0,
                                         trim_bases=0, transversions_only=False)
            and control["iterations"] == 64 and control["chains"] == 2 and control["trace_rows"] == 128
            and control["diagnostics_retained"] and control["source_counts_bytes_equal"],
            "Original public-derived BAM control differs")
    study = report("STUDY-EMPIRICAL.json")
    expected = dict(jar_sha256=jar, source_commit="46c2b9c9fa82c2507f2b084f0b37d862a0825f4b",
                    upstream_release='1.0-11', P045_controls_linked_to_published_specimens=6, P071_unlinked_technical_controls=1,
                    selected_reads_total=14000, templates_per_read=312, source_native_byte_identical_count_files=7,
                    informative_rows_in_identical_count_files=12012, draws_compared=28000, draws_within_both_tolerances=28000,
                    chains_per_control=2, iterations_per_chain=2000, alpha=0.1, seed=11,
                    controls_with_gelman_upper_at_most_1_05=5, matched_P045_controls_with_gelman_upper_at_most_1_05=5,
                    matched_P045_median_absolute_MAP_difference_percentage_points=0.713106)
    require(all(study[key] == value for key, value in expected.items())
            and study["max_absolute_authentic_fraction_difference"] <= study["tolerances"]["authentic_fraction_absolute"]
            and study["max_absolute_log_likelihood_difference"] <= study["tolerances"]["log_likelihood_absolute"],
            "Real-read counts, trace, study linkage or numerical comparison differs")
    retention = report("STUDY-RETENTION.json")
    require(retention["study_files"] == 119 and retention["archive_bytes"] > 0
            and len(retention["sha256"]) == len(retention["member_manifest_sha256"]) == 64
            and "all original private member sizes and sha-256 digests matched" in retention["verification"].lower(),
            "Private study members lack a verified recovery copy")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=jar)

def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record, roles = qualify_package()
    record["study_evidence"] = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/contammix/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    initial = json.loads(raw_git(BASE, ORIGINAL_ROLES))["families"][TOOL]["papers"]
    require(roles["screened"] == len(papers) == 250 and roles["direct"] == sorted(initial) == IDS
            and all(roles["papers"][pid]["primary"] == initial[pid]["primary"] and roles["papers"][pid]["reported_version"] is None
                    for pid in IDS), "Paper roles or unreported versions differ")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior contamMix coverage differs")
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
    require(frequencies == {1:174, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, contammix_scope=SCOPE, implementation_status_counts=dict(counts))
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
    notice = ("contamMix mitochondrial contamination estimates", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
