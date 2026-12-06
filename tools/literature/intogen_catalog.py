"""Reproduce IntOGen release lookups, driver inference controls and the two-study catalog transition."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

import warp_exome_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="5f3a8230e5fd8034f4c7b7aa926791e50a643204"
DIR="docs/literature/intogen/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/intogen/WORKFLOW.md","src/main/java/org/jlinalg/cli/IntogenCli.java"
NOTICE,TOOL="intogen-notice","intogen"
NATIVE=["intogen "+s for s in ("lookup","stouffer","schulze","tiers")]
UPSTREAM=["intogen "+s for s in ("ballots-original","combine-original","dndscv-original")]
COMMANDS=NATIVE+UPSTREAM
PRODUCER="868ebcaa0f7d0d494ff2eebdbce8a32b55e2e374fce610dbcbeffa43427aceb9"
SOURCE_COMMIT="d360000e1d47bd184a5f7d446efa05c79d5b716c"
REVISION="ac28bb1326985aa49103914ef3c6b8474e063d89"
DETAIL=("Native Java retrieves cohort-specific driver evidence from the 2020, 2023 and 2024 releases, counts exact gene memberships, "
        "computes weighted Stouffer significance, ranks method ballots with the Schulze election and assigns driver tiers and roles. "
        "The v2023 adapter runs original ballot extraction, combination and dNdScv. All 20,091 gene tests matched the original on a public prostate tumor cohort. The stock Nextflow test failed at its first task. A host diagnostic completed six preprocessing tasks before ProcessVariants failed.")
ACTION=("Supply matching driver and cohort releases. The colorectal disease code is COREAD in 2020 and COADREAD in the newer tables. "
        "Ragged annotation suffixes and missing driver roles are preserved. Use the original seven method tables for combination and supply the tested-gene and cancer-gene reference sets. "
        "Inspect missing method evidence, CGC eligibility and low optimized objective scores before interpreting a rank. SKIP3 identifies an unavailable reference or runtime. Correct the reported input or scientific error on FAIL2 and retry in a fresh directory.")
METHODS={
    "P042":("Used IntOGen v2023 to integrate seven somatic driver-gene methods across 1,364 breast cancers and compared driver recurrence with 14 external cohorts.",
            "Protein-coding driver discovery and comparison with external tumor cohorts"),
    "P169":("Queried the February 1, 2020 driver-gene resource for colorectal cancer evidence among 208 prioritized genes.",
            "Annotation of candidate genes using released colorectal driver cohorts"),
}
PAPER_NOTES={
    "P042":"The September 2024 compendium reproduces all 41 printed external recurrence counts. The May 2023 compendium contains 13 of 14 named cohorts. The study reported running v2023 for its own tumors. The seven original study-method tables are unavailable.",
    "P169":"Five of six paper-named colorectal drivers are present in both 2020 distributions. The authors name CDH1, which is absent from the released colorectal calls. Filtering by the exact COREAD disease code and selecting the TCGA_WXS_COADREAD cohort are distinct queries.",
}
STUDY_NOTE=" ".join(PAPER_NOTES.values())
PRIORITY=("**Prioritize the hdp R package next.** P036 extracted treatment-associated somatic mutational signatures using a patient/tissue hierarchy and 100 independent chains. "
          "P146 fitted signature exposures along patient phylogenies. Start with the original package's public mutational-signature vignette. Compare posterior components after label alignment, sample exposures and chain diagnostics. "
          "The R package names GPL v3 and the inherited sampler carries a research/education condition. Use the installed original on the research host and independent native summary routines. MaxQuant remains skipped pending a licensed archive. "
          "[P036](https://doi.org/10.1038/s41586-025-09792-4) · [P146](https://doi.org/10.1038/s41588-023-01545-1) · [Package, data and licenses](https://github.com/nicolaroberts/hdp)")
EVIDENCE=["PAPERS-SOURCE-ROLES.json","SOURCES.json","BUILD.json","NATIVE-COMPARISON.json",
          "ORIGINAL-COMBINATION.json","ORIGINAL-NATIVE.json","ORIGINAL-PROSTATE.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    n=prior.totals()
    return dict(n,scoped_families=n["scoped_families"]+1,native=n["native"]+1,missing_labels=n["missing_labels"]-1)


def source_record(cache):
    from intogen.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    source=audit(cache)
    require(source==read("PAPERS-SOURCE-ROLES.json") and source["articles_checked"]==250
            and {k:r["named_paragraphs"] for k,r in source["applied"].items()}=={"P042":[6,43,47],"P169":[49]}
            and set(source["additional_citations"])=={"P036","P084"},"IntOGen source uses and secondary citations must reproduce from all 250 frozen articles")
    return source


def release_source():
    src=read("SOURCES.json")
    archive=ROOT/"src/main/resources/org/jlinalg/omics/intogen/v2023.zip"
    require(src["release"]=="v2023" and src["commit"]==REVISION and src["archive_sha256"]==sha(archive.read_bytes())
            and src["pipeline_license"]=="GPL-3.0-or-later" and src["combination_license"]=="Apache-2.0",
            "Original v2023 version and notices changed")
    with zipfile.ZipFile(archive) as z:
        require({k:sha(z.read(k)) for k in z.namelist()}==src["files"] and
                {"combination/intogen_combination/create_tiers_drivers.py","combination/LICENSE.txt","LICENSE","build/containers/dndscv/dndscv.R"}<=set(src["files"]),
                "The bundled original source must match all recorded hashes")
    return {"commit":REVISION,"archive_sha256":src["archive_sha256"],"files":len(src["files"])}


def check_native(producer):
    d=read("NATIVE-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==producer,"Native tables and tiers require the verified package")
    expected={"2020-current":(3333,221),"2020-legacy":(3333,221),"2023":(4360,266),"2024":(4478,271)}
    require(set(d["compendia"])==set(expected),"Missing dated or legacy archive control")
    for k,(rows,cohorts) in expected.items():
        v=d["compendia"][k]
        require((v["source_and_native_driver_rows"],v["source_and_native_cohorts"])==(rows,cohorts)
                and all(v[x] for x in ("all_raw_driver_and_cohort_fields_equal","all_numeric_and_named_evidence_fields_equal",
                    "all_gene_membership_counts_equal","archive_and_extracted_products_byte_identical")),"An original compendium call or cohort differs in "+k)
    tier=d["tier_controls"]
    require(set(tier)=={"original_generated_seven_method_cohort","thresholds_and_cgc_rescue","singleton","no_eligible_fdr"} and all(set(r)=={"01","05"} for r in tier.values()),
            "Missing original driver tier boundary controls")
    for name,rows in tier.items():
        for r in rows.values():
            require(r["all_keyed_fields_match"] and r["tier_and_role_decisions_all_equal"] and r["rank_order_equal"]
                    and r["maximum_numeric_absolute_error"]<=1e-12 and ((r["rows"]==0 and r["columns"]==14) if name in ("singleton","no_eligible_fdr") else r["rows"]>0),
                    "The original tier, mode or empty header changed in "+name)
    return {"compendia":d["compendia"],"tier_controls":tier}


def paper_checks(producer):
    data=read("STUDY-COMPARISON.json")
    p,q=data["P042"],data["P169"]
    require(data["status"]=="PASS" and data["jar_sha256"]==producer and p["primary_seven_method_refit"]=="SKIPPED_MISSING_STUDY_INPUTS"
            and not q["full_reported_overlap_reproduced"],"Missing historical study limitations or producer identity")
    require([(r["release"],r["selected_cohorts"],r["exact_figure_values"]) for r in p["cases"]]==[("2023",13,14),("2024",14,41)]
            and p["cases"][1]["published_sample_sizes_matched"]==14 and all(r["published_driver_genes"]==41 for r in p["cases"]),
            "The 2023 reported pipeline release and the 2024 externally matching cohort compendium must remain distinct")
    require(len(q["cases"])==6 and all(r["query_rows"]==208 and not r["additional_genes"] and r["unfiltered_CDH1_records_in_selected_cohorts"]==0
            for r in q["cases"]),"Changed P169 release variants or exact gene table")
    for r in p["cases"]+q["cases"]:
        require(r["command_exit"]==0 and r["all_selected_driver_and_cohort_fields_equal"] and r["all_query_evidence_equal"],
                "Genuine study lookup failed for "+r["case"])
    for r in q["cases"]:
        if r["case"].endswith("all-COREAD"):
            require((r["selected_cohorts"],r["all_cohort_driver_rows"],r["selected_driver_rows"],r["positive_genes"])==(7,147,15,5)
                    and r["reported_but_absent"]==["CDH1"],"Original colorectal cohort union or reported discrepancy changed")
        elif r["case"].endswith("TCGA-only"):
            require(r["selected_cohorts"]==1 and r["positive_genes"]==5 and r["reported_but_absent"]==["CDH1"],"Exact TCGA colorectal result changed")
        else:
            require(r["case"].endswith("literal-COADREAD") and r["selected_cohorts"]==r["positive_genes"]==0,"Unexpected literal disease-code match")
    return {"P042":p,"P169":q}


def refs(name,count):
    data=read(name)
    objects=data["objects"]
    require(data["status"]=="PASS" and len(objects)==count and len({r["uri"] for r in objects})==count and
            all(str(r["generation"]).isdigit() and r["full_generation_readback_verified"] and len(r["sha256"])==64 and r["bytes"]>0 for r in objects),
            "Incomplete reference generation verification in "+name)
    if name.startswith("STUDY"):
        require(data["gcs_bytes"]==43639730 and len(data["publisher_only"])==1 and data["publisher_only"][0]["sheet"]=="ST11",
                "Individual-level publisher workbook must retain its separate recovery path")
    return {"objects":count,"verified_bytes":sum(r["bytes"] for r in objects)}


def software_checks(producer):
    r,c,p,n=[read("ORIGINAL-"+k+".json") for k in ("RUNTIME","COMBINATION","PROSTATE","NATIVE")]
    require(r["status"]=="VERIFIED" and r["source_commit"]==REVISION
            and all(v["status"]=="PASS" and v["jar_sha256"]==producer and v["source_commit"]==REVISION for v in (c,p,n)),
            "Runtime, direct method or voting control disagrees with the package/release")
    stock,host=(r[k] for k in ("original_stock_workflow","original_host_processes"))
    require((r["configured_images"],r["active_images"],r["inactive_configured_image"])==(13,12,"mutrate.simg")
            and r["packaged_preflight"]["exit"]==3 and r["packaged_preflight"]["jar_sha256"]==producer and
            len(set(r["packaged_preflight"]["missing_active_images"]))==12,"Original active images and packaged preflight status changed")
    require(stock["engine_exit"]==1 and stock["tasks"]==[{"process":"ParseInput","status":"FAILED","exit":"127"}]
            and host["engine_exit"]==0 and sum(v["status"]=="COMPLETED" and v["exit"]=="0" for v in host["tasks"])==6
            and [v for v in host["tasks"] if v["status"]!="COMPLETED"]==[{"process":"ProcessVariants","status":"FAILED","exit":"127"}],
            "Original process failures must remain visible even when Nextflow exits zero")
    require(c["artificial_reference_positives"]==15 and len(c["method_input_rows"])==7 and set(c["method_input_rows"].values())=={100}
            and len(c["artifacts"])==8 and all(v.get("mapping_equal",v.get("max_abs_error",1)<=1e-10) for v in c["artifacts"].values()),
            "Missing original seven-method combination or an intermediate differs")
    require((p["samples"],p["donors"],p["input_mutations"])==(112,112,5764)
            and sorted(t["rows"] for t in p["tables"].values())==[5746,20091,20091]
            and all(t["decompressed_bytes_equal"] for t in p["tables"].values())
            and p["empty_control"]=={"original_exit":0,"original_header_only_outputs":3,"packaged_exit":2,"packaged_diagnosis":True},
            "Changed original prostate cohort reanalysis or zero-information control")
    cases=n["cases"]
    require(len(cases)==4 and {v["top"] for v in cases}=={40,100} and
            {v["case"] for v in cases}=={"seven_constructed_methods","released_prostate_dndscv"},
            "Both ballot thresholds and both independent scientific input sources are required")
    for v in cases:
        keys=["ballots","probabilities","schulze"]
        for k in keys:
            require(v[k]["exact_keys"] and v[k]["rows"]>0,"Missing original method probability, ballot or election result")
    for v in cases:
        full=v["case"]=="seven_constructed_methods"
        require(v["probabilities"]["rows"]==(100 if full else 20091),"Driver-test probability population changed")
        if full and v["top"]==40:
            require(v["original_step3"]["exact_keys"] and v["stouffer"]["exact_keys"] and
                    max(v["stouffer"]["numeric_max_abs_errors"].values(),default=0)<=1e-12,
                    "Original combined statistics and Schulze ranks differ")
    return {"generated_combination":c["artifacts"],"real_prostate_method":p,"method_tables":cases,
            "full_original_nextflow":{"qualified":False,"original_stock_workflow":stock,"original_host_processes":host,"action":r["action"]}}


def build_checks():
    b=read("BUILD.json")
    require(b["status"]=="PASS" and b["jar_bytes"]==250865589 and b["jar_sha256"]==PRODUCER and b["source_commit"]==SOURCE_COMMIT
            and b["local_tests"].get("org.jlinalg.cli.IntogenNativeTest")==6 and sum(b["local_tests"].values())==11 and len(b["local_tests"])==2
            and len(b["packaged_cases"])==9 and len(b["tested_jar_class_sha256"])==17 and len(b["packaged_resource_sha256"])==2
            and {"source","weighted","without-cgc","election","invalid-ballot","missing-panel","missing-combination-references","missing-nextflow-images"}<=set(b["packaged_cases"]),
            "Missing source identity, final JUnit suite or packaged original/native controls")
    commit=b["source_commit"]
    require(len(b["source_sha256"])==18 and ENTRY in b["source_sha256"] and
            all(sha(subprocess.check_output(["git","cat-file","blob",commit+":"+k],cwd=ROOT))==v for k,v in b["source_sha256"].items()),
            "Source or test hash differs from the tested commit")
    classes=b["tested_jar_class_sha256"]
    require(all("org/jlinalg/cli/Intogen"+s+".class" in classes for s in ("Native","NativeTiers","Cli","Election","Stouffer","Original")),
            "Missing compiled native or original operation")
    return b


def qualify():
    build=build_checks()
    producer=build["jar_sha256"]
    require(all((ROOT/DIR/k).is_file() for k in ("PAPERS.md","WORKFLOW.md","NATIVE.md")),"Missing command, native or study guide")
    return {"jar_sha256":producer,"jar_bytes":build["jar_bytes"],"source_commit":build["source_commit"],"source_sha256":build["source_sha256"],
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,
            "additional_commands":{"intogen export-source":"Verified source and bundled notices","intogen run-original":"Exposed; complete pipeline remains unqualified"},
            "released_source":release_source(),"native_scientific_comparison":check_native(producer),"original_comparisons":software_checks(producer),
            "study_comparisons":paper_checks(producer),"original_references":refs("ORIGINAL-REFERENCES.json",2),"study_references":refs("STUDY-REFERENCES.json",9),
            "evidence_sha256":{name:sha((ROOT/DIR/name).read_bytes()) for name in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize IntOGen next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + STUDY_NOTE + " " + ACTION + " [Commands](intogen/WORKFLOW.md) · [Study evidence](intogen/PAPERS.md)"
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
            "Prior IntOGen labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {e["sha256"] for e in role["evidence"]}, "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_comparison=DIR + "ORIGINAL-COMBINATION.json", study_comparison=DIR + "STUDY-COMPARISON.json")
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
    summary.update(current_effective_registry=REGISTRY, intogen_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_intogen(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_intogen(papers) == without_intogen(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("IntOGen driver discovery and cohort tables", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["PAPERS-SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public IntOGen evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied IntOGen roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
