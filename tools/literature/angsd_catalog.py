"""Publish and verify ANGSD male-X count and contamination coverage in the fixed 250-paper methods catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import leehom_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "807f65062ccccf8e5374b3c8282aab9c14b702f7"
SCIENCE = "87b1da06285e3e169d66b3d00b8e09aafbd83cb9"
PROMOTION = "7bab6aec6831fcf353b98a0e92eed3a61885f9dc"
STUDY_ADDENDUM = "938b77c69f3f5c24a31a027f4a924b17dd40fdea"
DIAGNOSTIC = "8a5184976e1b14cb60a25fc5767c9de9b76beff2"
COEFFICIENTS = "8345b2519002026677a6eba25ae4e9f3d546fae7"
CORRECTED = "87d000e25ffead216bfff512d4121c5af2196356"
EMPIRICAL = "STUDY-P071-EMPIRICAL.json"
DIR = "docs/literature/angsd/"
GUIDE = "literature/angsd/README.md"
SCOPE, REGISTRY, SOURCE = [DIR+f for f in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
ENTRY = "src/main/java/org/jlinalg/cli/AngsdCli.java"
NOTICE = "angsd-notice"
NATIVE = ["angsd counts","angsd estimate"]
UPSTREAM = ["angsd original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHODS = {
    "P002": "Estimated nuclear contamination on the male human X chromosome with ANGSD 0.935 in nf-core/eager 2.3.4. The workflow required mapping and base quality of at least 30 and counted sites from X:5,000,000 to 154,900,000 before estimating contamination with its HapMap panel.",
    "P071": "Estimated nuclear contamination in male Shimao individuals using X-chromosome data. The study also checked contamination with HapCon and reported separate mitochondrial estimates."
}
NOTES = {"P002": "The paper identifies four males and reports 0.0 ± 0.0 contamination. Its nf-core/eager v2.3.4 workflow pins ANGSD 0.935 and sets both mapping and base quality to 30. None of the 26 archive records provided a separately identified human X-chromosome input or the original ANGSD report. The human method was validated with independent human data.", "P071": "Supplementary Table 1 covers 207 people, including 95 reported males. It contains 44 ANGSD values and 91 HapCon values, with both estimates for 41 people. Three complete deposited BAMs yielded zero or one informative SNP window, which precluded reliable jackknife uncertainty. Count records matched in all four coded technical controls. On the fourth BAM, the initial package matched 14 of 16 fitted fields at the precision printed by ANGSD 0.935, including all eight point estimates. The finite Method 1 maximum-likelihood jackknife standard errors differed for both the old and new likelihoods. The corrected package matched all 16 fitted fields under the original tolerance. The correspondence between these controls and the published participant estimates is unknown."}
DETAIL = ("Native Java counts A/C/G/T bases from one human BAM into the ANGSD binary counts format and estimates contamination on the male X chromosome using both likelihood and method-of-moments models. "
          "The original adapter runs ANGSD 0.935 or 0.944 with its matched reference panel.")
OVERVIEW = ("Across seven measured profiles, all 4,828,022 original coordinate and count records matched Java byte for byte. "
            "An independent SAMtools pileup matched all 2,521,728 records across four profiles. In the original nine validation comparisons, the Java estimates matched 144 numerical fields at the original program’s display precision.")
ACTION = ("Use the exact BAM chromosome name and a matching human X allele-frequency reference. Apply the study's mapping/base quality thresholds and check the count of informative SNPs before interpreting estimates. "
          "For SKIP3, restore the named sample, panel or runtime. For FAIL2, inspect WARNINGS.md, reference build, covered flanks and the historical release. Report low-information results with their uncertainty. Use the corrected package for the multi-window comparison. Above the default depth limit of 200, use original ANGSD 0.935 when you need its jackknife output at the exact printed precision.")
NEXT = ("**Next native priority is Image Studio band quantification (six papers).** P001 and P018 report normalized band measurements, and P174 quantified Western-blot protein levels. P020 describes scanning and visualization, P144 describes immunoblot analysis, and P057 supplies a separate gel-quantification observation. "
        "The vendor publishes calculation rules for signal, background and normalization together with tutorial images. Validate the measurement operation against the vendor's numerical band table and available human research images. Instrument acquisition remains a separate workflow. "
        "[Paper roles](omics-2023-2026/catalog.md) · [LI-COR calculation reference](https://www.licorbio.com/support/contents/software/image-studio/reference.html) · [Vendor tutorial images](https://www.licorbio.com/image-studio/resources)")
FOLLOW = ("**Next genetics-specific priority is ContamMix (P045 and P071).** Both studies estimated mitochondrial contamination. The authors publish their R implementation of the mitochondrial mixture model. "
          "[Direct paper uses](readv2/ADDITIONAL-ROLES.json) · [Original source](https://github.com/plfjohnson/contamMix)")

def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    for left,right in [("**385 tool families**","**386 tool families**"),("137 native Java","138 native Java"),
                       ("189 missing labels","188 missing labels"),("leehom/REGISTRY.json","angsd/REGISTRY.json")]:
        require(intro.count(left)==1,"Prior coverage sentence differs: "+left)
        intro=intro.replace(left,right)
    current,=[s for s in sections if s.startswith("**Next executable priority is ANGSD")]
    old_next,=[s for s in sections if s.startswith("**ContamMix also has two verified")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 189")]
    # 188 / 66 = 2.848, 188 / 103 = 1.825, 188 / 30 = 6.267, 188 / 26.5 = 7.094.
    eta=old_eta.replace("189","188").replace("2.9 weeks","2.8 weeks").replace("eight occur in two papers","seven occur in two papers")
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Historical ETA links changed")
    queue=[s for s in sections if s.startswith(("**Also queued for human GWAS","**Other candidates.","**Higher-use vendor"))]
    other=[s for s in sections if s not in [current,old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](angsd/README.md)",OVERVIEW+" [Count comparisons](angsd/COUNTS.md)",
                        " ".join(pid+" — "+note for pid,note in NOTES.items())+" [Studies](angsd/PAPERS.md)",ACTION,NEXT,FOLLOW,*queue,eta,*other]).encode()

def source_audit(cache):
    scan=runpy.run_path(str(ROOT/"tools/literature/angsd/study_roles.py"))["audit"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()) and scan["status"]=="PASS" and scan["screened"]==250
            and scan["direct"]==list(METHODS),"Human-source role audit differs")
    return scan

def frozen_file(commit, name):
    raw = raw_git(commit, DIR + name)
    local = (ROOT / DIR / name).read_bytes()
    require(raw.replace(b"\r\n", b"\n") == local.replace(b"\r\n", b"\n"), "Checkout differs from frozen " + name)
    return raw


def study_addendum(jar):
    guide = raw_git(STUDY_ADDENDUM, DIR + "PAPERS.md")
    raw = frozen_file(STUDY_ADDENDUM, EMPIRICAL)
    report = json.loads(raw)
    expected = {
        "status": "PARTIAL", "paper": "P071", "package_sha256": jar,
        "complete_public_human_deposited_BAMs": 4, "all_decompressed_counts_equal": True,
        "zero_informative_window_warning": 1, "single_informative_window_warning": 2,
        "multiple_informative_window_comparisons": 1, "multiple_window_fitted_fields_compared": 16,
        "multiple_window_fitted_fields_agree": 14, "multiple_window_fitted_fields_outside_tolerance": 2,
        "multiple_window_outside_tolerance_by_field": {"Method 1 new_llh SE_ML": 1, "Method 1 old_llh SE_ML": 1},
    }
    require(all(report.get(key) == value for key, value in expected.items()), "Fourth-file study qualification differs")
    require(b"(" + EMPIRICAL.encode() + b")" in guide and "original ANGSD 0.935" in report["user_action"],
            "Supplement link or action differs")
    return {"commit": STUDY_ADDENDUM, "evidence_sha256": {"PAPERS.md": sha(guide), EMPIRICAL: sha(raw)},
            "status": report["status"], "user_action": report["user_action"]}


def corrected_study(jar):
    files = {}
    def evidence(commit, name):
        raw = frozen_file(commit, name)
        files[name] = {"commit": commit, "sha256": sha(raw)}
        return json.loads(raw) if name.endswith(".json") else raw

    diagnostic = evidence(DIAGNOSTIC, "STUDY-P071-JACKKNIFE.json")
    require(diagnostic["historical_empirical_commit"] == STUDY_ADDENDUM and diagnostic["examined_package_sha256"] == jar
            and diagnostic["all_informative_sites_included"] and diagnostic["comparison_count_per_implementation"] == 2
            and max(diagnostic["maximum_relative_difference_from_score_root"].values()) < 0.000022,
            "Historical independent jackknife diagnostic differs")
    profiles = evidence(COEFFICIENTS, "NATIVE-CORRECTED-PROFILES.json")
    limit = evidence(COEFFICIENTS, "LOG-BINOMIAL.json")
    study = evidence(CORRECTED, "STUDY-P071-CORRECTED.json")
    retention = evidence(CORRECTED, "STUDY-CORRECTED-RETENTION.json")
    prior = evidence("ab7557e943f7f9a341f78f5025e72bc4c69322ef", "STUDY-PRIVATE-RETENTION.json")
    require(prior["complete_member_readback"] and prior["member_count"] == 101 and retention["complete_new_member_readback"]
            and study["historical_archive_sha256"] == retention["historical_archive_sha256"] == prior["archive_sha256"]
            and retention["corrected_package_sha256"] == study["package_sha256"] and retention["physical_new_members"] == 6
            and retention["unchanged_members_restorable_from_v1"] == 10, "Private study recovery differs")
    guide = evidence(CORRECTED, "PAPERS.md")
    corrected = profiles["package_sha256"]
    require(corrected != jar and profiles["baseline_package_sha256"] == study["historical_package_sha256"] == jar
            and study["package_sha256"] == limit["package_sha256"] == corrected, "Revised package identities differ")
    require(profiles["status"] == "PASS" and profiles["profiles"] == profiles["byte_identical_site_tables"]
            == profiles["byte_identical_selected_count_tables"] == 9 and profiles["fitted_fields_compared"]
            == profiles["fitted_fields_within_original_display_tolerance"] == 144, "Revised validation profiles differ")
    require(limit["default_exact"] == limit["default_cases"] == 20301 and limit["higher_exact"] == 261532
            and limit["higher_cases"] == 261545, "Default and higher-depth accuracy bounds differ")
    require(study["status"] == "PASS" and study["paper"] == "P071" and study["original_ANGSD_revision"] == "0.935"
            and study["complete_deposited_BAMs_recounted"] == 4 and study["all_decoded_counts_equal_to_original"]
            and study["all_site_tables_byte_identical_to_historical_package"] and study["all_count_QC_metrics_and_warnings_identical"]
            and study["zero_window_warning_controls"] == 1 and study["single_window_warning_controls"] == 2
            and study["previously_discordant_now_matching"] == 2 and study["previously_matching_fields_still_matching"] == 14
            and study["multi_window_fields_compared"] == study["multi_window_fields_matching"] == 16
            and not study["remaining_fields_outside_tolerance"], "Revised study comparison differs")
    require(all(name in guide for name in (b"STUDY-P071-EMPIRICAL.json", b"STUDY-P071-CORRECTED.json")),
            "The guide must retain the original study outcome and its requalification")
    return {"commit": CORRECTED, "package_sha256": corrected, "status": study["status"], "evidence": files}


def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".json",".md",".tsv")) and "CLEANUP" not in p)
    needed={"README.md","COUNTS.md","PAPERS.md","ORIGINAL.md","SOURCE-ROLES.json","COUNT-COMPARISON.json",
            "PACKAGE.json","ORIGINAL-COMPARISON.json","ORIGINAL-SOURCE.json","ORIGINAL-REFERENCE.json","ORIGINAL-RETENTION.json",
            "NATIVE-RESULTS.json","NATIVE-INDEPENDENT.json","STUDY-P071-TABLE.json","STUDY-P071-SPARSE.json","STUDY-P002-HOST.json","STUDY-REFERENCES.json"}
    require(needed.issubset(names),"Missing frozen evidence "+str(needed.difference(names)))
    hashes,reports={},{}
    for name in names:
        # Validate the current files at the final study pin and retain the original qualification separately.
        frozen_file(CORRECTED,name)
        raw=raw_git(SCIENCE,DIR+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):reports[name]=json.loads(raw)
    require(hashes==json.loads(raw_git(PROMOTION,SCOPE))["evidence_sha256"],"Original promotion evidence differs")
    count=reports["COUNT-COMPARISON.json"]
    require(count["status"]=="PASS" and count["source_versions"]==["0.935","0.944"] and count["source_profile_comparisons"]==7 and
            count["equal_decoded_binary_records"]==4828022 and count["equal_acgt_cells"]==19312088 and count["equal_record_bytes"]==96560440 and
            count["total_base_observations_across_profiles"]==14177620 and count["independent_exact_records"]==2521728 and count["independent_samtools_profiles"]==4
            and count["all_input_hashes_rechecked"] and count["all_original_native_outputs_equal"],"Original BAM counts or independent pileups differ")
    native,original=reports["NATIVE-RESULTS.json"],reports["ORIGINAL-COMPARISON.json"]
    jar=reports["PACKAGE.json"]["final_jar_sha256"]
    require(jar==count["package_sha256"]==native["package_sha256"]==original["package_sha256"] and native["status"]==original["status"]=="PASS"
            and native["comparison_profiles"]==9 and native["matched_numeric_fields"]==144 and native["matched_site_windows_across_profiles"]==1806
            and native["native_bam_to_estimate"]["all_site_and_estimator_tables_equal"] and native["native_bam_to_estimate"]["decompressed_counts_equal"],
            "Source, native estimators, or study end-to-end comparison differs")
    require(original["profiles"]==6 and original["estimator_rows"]==24 and original["byte_matched_count_vectors"]==3 and
            original["byte_matched_debug_exports"]==6 and original["versions"]==count["source_versions"],"Original engine qualification differs")
    package=reports["PACKAGE.json"]
    require(not package["github_actions_used"] and package["focused_tests"]=={"org.jlinalg.cli.AngsdCountsTest":5,
            "org.jlinalg.cli.AngsdOriginalTest":3,"org.jlinalg.cli.AngsdXEstimateTest":4},"Qualified tests or package differ")
    independent=reports["NATIVE-INDEPENDENT.json"]
    require(independent["status"]=="PASS" and independent["independent_full_sample_moment_checks"]==36 and independent["independent_full_sample_ml_checks"]==34
            and independent["reconstructed_site_windows_across_profiles"]==1806,"Independent estimator reconstruction differs")
    table=reports["STUDY-P071-TABLE.json"]
    sparse=reports["STUDY-P071-SPARSE.json"]
    require(table["participants"]==207 and table["reported_sex"]["M"]==95 and table["ANGSD_reported"]==44 and table["HapCon_reported"]==91 and table["both_reported"]==41,
            "Authors' published study counts differ")
    require(sparse["complete_public_human_deposited_BAMs"]==3 and sparse["all_decompressed_counts_equal"] and sparse["zero_informative_window_warning"]==1
            and sparse["single_informative_window_warning"]==2 and sparse["package_sha256"]==jar,"Sparse human-study evidence differs")
    source=reports["ORIGINAL-SOURCE.json"]["releases"]
    require(source["0.935"]["revision"]=="fe3546fd4a8cb1f7462799b38b0aac620ca40fe0" and source["0.944"]["revision"]=="32460d5932208f9bab12b26ba2bb1b0e8b4050d3",
            "Verified author release pins differ")
    archived=reports["ORIGINAL-RETENTION.json"]
    require(archived["full_readback"] and archived["bytes"]>0 and archived["members"]>0 and len(archived["archive_sha256"])==64,"Original private archive readback differs")
    refs=reports["ORIGINAL-REFERENCE.json"]["objects"]
    study_refs=reports["STUDY-REFERENCES.json"]["objects"]
    require(len(refs)>=8 and all(r["full_readback"] and r["generation"] and r["bytes"]>0 for r in refs.values())
            and len(study_refs)>=8 and all(r["complete_generation_readback"] and r["generation"] and r["bytes"]>0 for r in study_refs),"A reference lacks a complete readback")
    host=reports["STUDY-P002-HOST.json"]
    require(host["status"]=="PASS" and host["replay_status"]=="SKIPPED" and host["archive_runs"]==26 and host["explicit_X_file_rows"]==0
            and host["minimum_mapping_quality"]==host["minimum_base_quality"]==30 and host["host_males_reported"]==4
            and str(host["angsd_release_reported"])=="0.935" and host["human_pipeline_commit"]=="10bfbdff86607f816c4e1819e8ede0f5f00ea2ac",
            "Human-only workflow evidence or skip reason differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,study_addendum=study_addendum(jar),corrected_study=corrected_study(jar),jar_sha256=jar,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=source_audit(cache)
    record=qualify()
    item,=[x for x in tools if x["id"]=="angsd"]
    provider,=[x for x in registry if x["id"]=="angsd"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Prior coverage differs")
    source_proof=json.loads(raw_git(BASE,"docs/literature/readv2/ADDITIONAL-ROLES.json"))["families"]["angsd"]["papers"]
    for pid,role in METHODS.items():
        paper,=[p for p in papers if p["paper_id"]==pid]
        event,=[r for r in paper["tools"] if r["tool_id"]=="angsd"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="angsd" and r["pmcid"]==paper["pmcid"]]
        source=source_proof[pid]
        require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"] and
                source["doi"]==paper["doi"] and source["pmcid"]==paper["pmcid"],"Historical source locator differs for "+pid)
        for row in [event,review]:
            row.update(use_summary=role,implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                        initial_record="docs/literature/readv2/ADDITIONAL-ROLES.json",qualified_releases=["0.935"] if pid=="P002" else ["0.935","0.944"],historical_release_reported=pid=="P002")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:174,2:7,3:3,4:1,5:1,6:2},"Missing label frequency distribution differs")
    summary.update(current_effective_registry=REGISTRY,angsd_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="angsd"]==[x for x in rows if x[key]!="angsd"],"Unrelated row changed in "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="angsd"]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=list(METHODS),
                 new_observations=0,missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 covered_families=["angsd"],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(o) for p,o in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    study=" ".join(pid+" "+note for pid,note in NOTES.items())
    notice=("ANGSD human X-chromosome counting and nuclear contamination",census,DETAIL+" "+OVERVIEW+" "+study,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    # Either the pre-promotion catalog or its exact published promotion can advance.
    if args.apply and (ROOT/SCOPE).is_file():
        before.update({path:raw_git(PROMOTION,path) for path in after})
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
