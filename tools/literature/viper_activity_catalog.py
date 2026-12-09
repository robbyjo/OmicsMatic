"""Qualify three distinct P134 operations provided by the VIPER software suite."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import germline_ibd_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode, frozen = prior.raw_git, prior.sha, prior.encode, prior.frozen
BASE = "764b94859cf3d5f65056f1950a11456486c3dcf6"
PACKAGE = "ca280faa096cc45fc4f386b2ac7e856f7f9a7432"
STUDY = "8c2f9f9129cbed5f34bec079ab9250b96099edbf"
JAR = "dd591fdcfd52d5a6de8743d945fb5c5a549e1e0f177078d29e049111bf3870a4"
TOOL = "viper-activity"
DIR = "docs/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = TOOL + "-notice"
ENTRY = "src/main/java/org/jlinalg/cli/ViperActivityCli.java"
STATUS = "native-subset-validated"
IDS = ["P134"]
OPS = {"area": ["area"], "viper": ["ttest", "viper"], "metaviper": ["meta"]}
NATIVE = [TOOL + " " + k for k in ("area", "viper", "meta", "ttest")]
UPSTREAM = [k + "-original" for k in NATIVE]
DIGEST = {"area": "597ca34ec0420567f98969bbfd3711b528ebde384343b37aadc4b3b0dc3a7d22",
          "viper": "7f19e8b94c5f7ad8b290f4c0c21fd721d1143a2fda3bbe3063c006def0884d3c",
          "metaviper": "597ca34ec0420567f98969bbfd3711b528ebde384343b37aadc4b3b0dc3a7d22"}
DETAILS = {
    "area": "Native Java computes signed and unsigned weighted analytic rank enrichment (ES and NES) from a supplied expression signature and regulon.",
    "viper": "Native Java computes the two-group pooled Student t statistic and two-sided p-value used for a differential signature. It also estimates single-network protein activity from supplied expression and regulons.",
    "metaviper": "Native Java integrates per-network normalized enrichment scores for each regulator and sample using absolute-activity or sigmoid weights."}
DETAIL = ("One software suite provides three independently tested operations for human expression analysis, including "
          "aREA weighted enrichment, VIPER single-network activity and row-wise Student tests, and metaVIPER multi-network activity.")
ACTION = ("Match gene and sample identifiers, review target overlap and nonfinite scores, and record the signature transform, "
          "minimum regulon size and network weights. A missing runtime or input gives SKIP3 with setup steps. "
          "For FAIL2, correct the indicated expression, regulon or group columns and use a new output directory.")
RESULTS = "In P134's unperturbed cell-line data, each engine matched 101,792 gene-level two-group results. Across published activity tables and a pancreatic network, Java and GPL R agreed on 3,507 normalized and 37 raw enrichment scores. Figure 1g's analytic NES was 11.97 using the released tables. The figure reports 6.02 for its permutation analysis. On independent B-cell data the native multi-network scores matched 1,440 finite historical MIT pyVIPER scores. The full five-network P134 patient replay remains unavailable."


def totals():
    n = prior.totals()
    return dict(n, native=n["native"]+len(OPS), scoped_families=n["scoped_families"]+len(OPS),
                missing_labels=n["missing_labels"]-len(OPS))


def handover(previous):
    blocks = previous.decode().split("\n\n")
    for old, new in (("**393 tool families**", "**396 tool families**"), ("145 native Java", "148 native Java"),
                     ("181 missing labels", "178 missing labels"), ("germline-ibd/REGISTRY.json", TOOL+"/REGISTRY.json")):
        require(blocks[1].count(old)==1, "Previous handover census differs")
        blocks[1] = blocks[1].replace(old,new)
    pos, = [i for i,b in enumerate(blocks) if b.startswith("**Next human genetics priority is aREA and VIPER")]
    blocks.pop(pos)
    pos, = [i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 181")]
    for old, new in (("181","178"), ("2.8 weeks","2.7 weeks"), ("1.8–6.2 weeks","1.7–5.9 weeks"),
                     ("7.0 weeks","6.7 weeks"), ("169 occur in one paper","166 occur in one paper")):
        require(old in blocks[pos], "Previous queue estimate differs")
        blocks[pos] = blocks[pos].replace(old,new)
    queue = ("**Next human cancer methods priority is ARACNe in P134.** The authors used ARACNe to infer regulatory "
             "networks before estimating protein activity. Its implementation and verification can proceed using published data. "
             "MaxQuant (six papers) remains skipped by request pending a user-supplied licensed runtime. Guppy (five) needs "
             "an authorized runtime, matching signal inputs and models. DRAGEN (four) requires an eligible licensed platform and inputs. "
             "MSFragger (three) needs a licensed search executable and the correct protein database. "
             "[MaxQuant and implementation queue](omics-2023-2026/implementation-plan.md) · "
             "[Guppy requirements](../nanopore-qscore.md) · [DRAGEN requirements](../illumina-study-workflows.md) · "
             "[MSFragger requirements](msfragger/README.md)")
    return "\n\n".join(blocks[:2]+[DETAIL+" [Commands]("+TOOL+"/README.md)",RESULTS+" [Study evidence]("+TOOL+"/PAPERS.md)",ACTION,queue]+blocks[2:]).encode()


def qualify_package():
    details = {n: frozen(PACKAGE, DIR+n) for n in ("BUILD.json","NATIVE.md")}
    b = json.loads(details["BUILD.json"])
    require(b["status"]=="PASS" and b["java_release"]==17 and not b["hosted_actions_used"] and b["jar_sha256"]==JAR
            and b["total_tests"]==sum(b["focused_tests"].values()) and len(b["focused_tests"])==2
            and set(b["public_commands"])==set(NATIVE+UPSTREAM), "Packaged command qualification differs")
    for name,digest in b["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==digest, "Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={k:sha(v) for k,v in details.items()},package_sha256=JAR,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM)


def qualify_study():
    evidence = {}

    def report(name):
        data = frozen(STUDY, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data

    for name in ("README.md", "PAPERS.md", "ORIGINAL.md", "NATIVE.md", "CONTRAST.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["screened"] == 250 and roles["direct"] == IDS
            and set(roles["papers"]["P134"]["roles"]) == set(OPS) | {"aracne"}, "Paper methods audit differs")
    original = report("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["package_sha256"] == JAR and original["r_release"] == "1.6.1",
            "Original B-cell package comparison differs")
    for engine in ("native_summary", "original_summary"):
        check = original[engine]
        require(check["profiles"] == 9 and check["numeric_cells"] == 34968 and check["tables"] == 11
                and check["outside_tolerance"] == check["nonfinite_differences"] == 0
                and check["max_absolute_error"] < 1e-10, "B-cell numerical results differ: " + engine)
    python = report("PYTHON-COMPARISON.json")
    require(python["status"] == "MEASURED" and python["tag"] == "1.0.10" and python["package_sha256"] == JAR
            and python["git_commit"] == "f86bb900489daf18b749588f897ce70f2acc595b"
            and original["python_comparison_sha256"] == evidence["PYTHON-COMPARISON.json"], "Python comparison differs")
    for power in (1, 2, 4):
        cell = python["profiles"][f"bcell-power{power}"]
        require(cell["power"] == power and cell["genes"] == 6249 and cell["samples"] == 15 and cell["regulators"] == 32
                and cell["finite_scores"] == 480 and cell["outside_tolerance"] == 0 and cell["max_absolute_error"] < 1e-10
                and not cell["nonfinite_differences"], "Multi-network B-cell profile differs")
        zero = python["profiles"][f"zero-power{power}"]
        require(zero["outside_tolerance"] == 0 and not zero["sample_order_identical"]
                and len(zero["nonfinite_differences"]) == 3
                and all(v["python"]=="0" and v["native"]=="NaN" for v in zero["nonfinite_differences"]),
                "Expected zero-denominator or sample ordering behavior differs")
    study = report("STUDY-COMPARISON.json")
    require(study["status"] == "PASS" and study["package_sha256"] == JAR and study["r_comparator_version"] == "1.6.1"
            and study["r_comparator_commit"] == "c7b6b9ce68691f934fcfcef1a33fba4253263cc8"
            and not study["historical_replay"]["complete_five_network_inputs_available"],
            "P134 source coverage or package comparator differs")
    figures = {"figure": {"nes":36, "es":36}, "mapk": {"nes":1, "es":1},
               "cpm":{"nes":1735}, "median-ratio":{"nes":1735}}
    require(set(study["profiles"]) == set(figures), "Study profiles differ")
    for profile, metrics in figures.items():
        measures = study["profiles"][profile]["comparators"]
        require(set(measures)=={"java","direct","original"}, "Study engines differ")
        for record in measures.values():
            require(set(record)==set(metrics) and all(record[m]["rows"] == n and
                    max(record[m]["max_abs_error_from_direct"],record[m]["max_abs_error_from_independent"]) < 1e-10
                    for m,n in metrics.items()), "P134 study score count or tolerance differs")
    mapk = study["figure1g"]
    require(mapk["measured_selected"] == 50 and mapk["published_nes"] == 6.02
            and abs(mapk["independent_nes"]-11.967523416916409) < 1e-10
            and mapk["maximum_table3_stouffer_error"] < 1e-10, "Figure 1g sensitivity differs")
    contrast = report("CONTRAST-COMPARISON.json")
    require(contrast["status"] == "PASS" and contrast["jar_sha256"]==JAR and contrast["direct_R_release"]=="1.6.1"
            and contrast["common_models"] == ["pooled"] and contrast["original_adapter_executed"]
            and len(contrast["comparison"]) == 4, "P134 two-group test definition or version differs")
    for engines in contrast["comparison"].values():
        require(set(engines)=={"ttest","ttest-original"}, "Contrast engines differ")
        for tests in engines.values():
            model=tests["models"]["pooled"]
            require(tests["rows"]==tests["direct_original"]["genes"]==25448 and "pooled" in tests["matched_models"]
                    and not any(model["disagreements"].values())
                    and max(tests["direct_original"]["max_finite_absolute_difference"].values()) < 1e-8,
                    "P134 contrast rows, nonfinite results or original comparison differ")
    report("CONTRAST-SENSITIVITY.json")
    refs = list(report("CONTRAST-REFERENCES.json")["objects"].values()) + report("STUDY-REFERENCES.json")["objects"]
    refs += [report("ORIGINAL-REFERENCES.json"), report("STUDY-XREF.json")]
    require(len(refs)==10 and all(int(a["generation"])>0 and a["bytes"]>0 and len(a["sha256"])==64
            and a["full_generation_readback"] for a in refs), "Reference restoration evidence differs")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=JAR), roles


def transition(cache):
    before = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record = qualify_package()
    record["study_evidence"],roles = qualify_study()
    audit = runpy.run_path(str(ROOT / "tools/literature/viper-activity/source_roles.py"))["audit"]
    require(json.loads(json.dumps(audit(cache)))==roles, "Whole-corpus source audit differs")
    paper, = [p for p in papers if p["paper_id"]=="P134"]
    family = {}
    display = []
    for tool,operations in OPS.items():
        item, = [x for x in tools if x["id"]==tool]
        provider, = [x for x in registry if x["id"]==tool]
        require(item["implementation_status"]==provider["current_coverage"]=="missing" and item["papers"]==IDS,
                "Prior coverage differs: "+tool)
        use, = [x for x in paper["tools"] if x["tool_id"]==tool]
        review, = [x for x in ledger["reviews"] if x["tool_id"]==tool and x["pmcid"]==paper["pmcid"]]
        role = roles["papers"]["P134"]["roles"][tool]
        require(role["primary"]["sha256"]==use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==DIGEST[tool],
                "P134 source passage differs: "+tool)
        for row in (use,review):
            row.update(implementation_scope_note=role["role"],source_role_qualification=dict(
                record=SOURCE,reported_version=role["reported_version"],source_role=role["role"]))
        native = [TOOL+" "+op for op in operations]
        upstream = [cmd+"-original" for cmd in native]
        qual = dict(applied_papers=IDS,status=STATUS,native_commands=native,upstream_commands=upstream,
                    public_commands=native+upstream,qualified_family_credit=1,implementation_scope=DETAILS[tool])
        family[tool] = qual
        for row in (provider,item):
            row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAILS[tool])
        item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAILS[tool],
                    validation_note=ACTION,public_commands=native+upstream,native_commands=native,upstream_commands=upstream,
                    current_qualification=SCOPE,public_CLI_available=True,project_adapter_available=True,
                    canonical_adapter_available=True,global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,
                    source_role_qualification=SOURCE,paper_role_coverage={"P134":role["role"]},
                    new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
        display.append((item,{"P134":{"use_summary":use["use_summary"],"primary":role["primary"]}}))
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:166,2:6,3:3,4:1,5:1,6:1}, "Missing paper frequencies differ")
    summary.update(current_effective_registry=REGISTRY,viper_activity_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
        including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked = reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Updated census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old = json.loads(before[path])
        former = old["reviews"] if path==META[7] else old
        require([r for r in rows if r[key] not in OPS]==[r for r in former if r[key] not in OPS],"Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p,tools=[t for t in p["tools"] if t["tool_id"] not in OPS]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper evidence changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=IDS,
                  new_observations=0,missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,
                  required_actions=ACTION,family_qualifications=family,software_suite="VIPER",covered_families=list(OPS),
                  qualified_family_credit=len(OPS),new_native_family_credit=len(OPS),new_upstream_family_credit=0)
    after = {p:encode(v) for p,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    census = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("Protein activity and expression signatures in pancreatic cancer",census,DETAIL+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,display,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
