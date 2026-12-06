"""Reproduce hdp's scientific and paper controls and its one-family catalog transition."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import intogen_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="a72b2ccbcac092f17f4d91c6928876294faff5db"
DIR="docs/literature/hdp/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/hdp/WORKFLOW.md","src/main/java/org/jlinalg/cli/HdpCli.java"
NOTICE,TOOL="hdp-notice","hdp-r"
NATIVE=["hdp summarize","hdp attribute"]
UPSTREAM=["hdp "+s for s in ("fit-original","sample-original","extract-original")]
COMMANDS=NATIVE+UPSTREAM
REVISION="c78989b537a3b1c677a10df6c23725dca10bdac5"
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","NATIVE-COMPARISON.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json",
          "ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java computes posterior signature profiles, sample exposures and shortest 95% credible intervals from aligned count draws. "
        "It also computes event attribution from released profiles and exposures. An adapter runs the original hdp v0.1.5 Gibbs sampler, with optional signature priors, "
        "and extracts components from original single- or multi-chain posterior objects. Sampling from a saved preactivation hdpState activates its held-out DPs independently for each chain while retaining frozen priors and active ancestors.")
ACTION=("Use the same mutation categories and component order across the count tables. Keep component 0 and include every posterior draw, including zero-count draws. "
        "The 95% limits are NaN with fewer than two informative draws. For a fresh prior use a source-compatible R runtime. Identical rounded pseudocount totals can cause the original to lose items, which the adapter reports. Supply the original hierarchy and per-chain seeds. "
        "SKIP3 identifies a missing input or runtime. Correct invalid inputs or a failed original fit reported as FAIL2 before retrying in a fresh output directory.")
METHODS={
    "P036":("Extracted mutational signatures from normal tissues after cancer treatment with the hdp R package, organizing samples by patient and tissue and running 100 independent chains.",
            "Hierarchical mutational signature extraction and per-mutation attribution"),
    "P146":("Fitted mutational signatures and their exposures along patient phylogenies with the hdp R package, using a hierarchy of patients and tree branches.",
            "Mutational signature inference on patient phylogenies"),
}
PAPER_NOTES={
    "P036":"The published 16 named components omit unassigned probability mass in all 157,429 scored SBS rows. Conditional on those components, attribution agrees for all 2,518,864 values within 1e-9. Estimating the omitted component from separate calibration observations also recovers 2,495,424 held-out raw probabilities to within 1.6e-14. The original unassigned profile itself was unavailable.",
    "P146":"The archived 20 chains with 100 draws each cover 152 branches and 103,301 mutations from 16 patients. Original and packaged extraction recover seven assigned signatures plus component zero. The separately published spectra contain nine assigned signatures plus component zero and list 1,139 clone rows. Only 63 archived branch identifiers match published clone identifiers. The 96 psoralen probabilities in Extended Data Figure 2 also differ from Table 5 and the Mendeley profile, with a maximum absolute difference of 0.00715.",
}
PRIORITY=("**Prioritize AmpliconArchitect next.** P011 reused Amplicon Repository reconstructions to compare repeat overlap at ecDNA and linear amplification breakpoints. "
          "P042 ran reconstruction on breast-cancer whole genomes. Verify breakpoint graph and cycle parsing against public reconstructed amplicons, then check original calling on a released example alignment with its seed intervals and matched reference. "
          "Document the original release and copy-number solver. Newer releases support Clarabel while older releases used MOSEK. MaxQuant remains skipped pending a licensed archive. "
          "[P011](https://doi.org/10.1038/s41586-026-11048-8) · [P042](https://doi.org/10.1038/s41586-025-09812-3) · [Original software](https://github.com/AmpliconSuite/AmpliconArchitect) · [Amplicon Repository](https://ampliconrepository.org/)")


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    n=prior.totals()
    return dict(n,scoped_families=n["scoped_families"]+1,native=n["native"]+1,missing_labels=n["missing_labels"]-1)


def source_record(cache):
    from hdp.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    r=audit(cache)
    require(r==read("PAPERS-SOURCE-ROLES.json") and r["articles_checked"]==250 and set(r["applied"])==set(METHODS),
            "Original hdp roles must reproduce from all 250 frozen articles")
    return r


def check_native(producer):
    n=read("NATIVE-COMPARISON.json")
    require(n["status"]=="PASS" and n["jar_sha256"]==producer and n["original_source_commit"]==REVISION
            and set(n["cases"])=={"public_300_sample_posterior","coda_edges"},"Missing original component-count or coda control")
    fit=n["cases"]["public_300_sample_posterior"]
    require((fit["draws"],fit["extracted_components"],fit["proportion_explained"])==(200,10,.986)
            and (fit["category"]["rows"],fit["dp"]["rows"])==(11*96,304*11),"Complete real posterior dimensions changed")
    for r in n["cases"].values():
        for k in ("category","dp","summary"):
            require(r[k]["ordered_labels_and_valid_draws_exact"] and r[k]["finite_values"]>0 and r[k]["maximum_absolute_error"]<=2e-14,
                    "A posterior mean, interval, draw count, component or explained proportion differs")
    edge=n["cases"]["coda_edges"]
    require(edge["category"]["single_valid_draw_rows"]>0 and edge["dp"]["zero_valid_draw_rows"]>0 and
            edge["category"]["matching_undefined"]>0,"Uninformative draws must retain the original undefined limits")
    return n["cases"]


PRODUCER="a521cebc31ff9143ab0a2ba3d2cd0670815e802532fea20f6900aab8e5667b06"


def check_build():
    b=read("BUILD.json")
    commit="c8e739b48b1153107f8671d2e60e20abb21c3b9d"
    require(b["status"]=="PASS" and b["jar_sha256"]==PRODUCER and b["jar_bytes"]==250895117
            and b["tested_implementation_commit"]==commit and b["upstream_hdp_reference_commit"]==REVISION
            and b["hosted_actions_used"] is False,"Scientific evidence must use the tested JAR and original package revision")
    tests=b["unit_and_regression_test_counts"]
    require(tests["org.jlinalg.cli.HdpNativeTest"]==4 and tests["org.jlinalg.cli.HdpWorkflowTest"]==5 and sum(tests.values())==22
            and len(b["windows_packaged_checks"])==5,"Missing native, original or workspace regression checks")
    classes=b["verified_packaged_entries"]
    java=("HdpNative","HdpAttribution","HdpCli","HdpOriginal","JLinAlgCli","FollowupSupport","NanoSeqCli")
    inputs=["src/main/java/org/jlinalg/cli/"+name+".java" for name in java]+["src/test/java/"+k.replace(".","/")+".java" for k in tests]
    resources=["org/jlinalg/hdp/"+name+".R" for name in ("model","output","worker")]
    inputs.extend("src/main/resources/"+n for n in resources)
    source={k:sha(subprocess.check_output(["git","cat-file","blob",commit+":"+k],cwd=ROOT)) for k in inputs}
    require(len(classes)==14 and all("org/jlinalg/cli/"+k+".class" in classes for k in java) and
            all(classes[n]==source["src/main/resources/"+n] for n in resources),"Packaged classes or R driver resources differ")
    return dict(b,source_commit=commit,source_sha256=source)


def reference_checks(name):
    d=read(name)
    files=d["objects"]
    require(d["status"]=="PASS" and files and len({x["uri"] for x in files})==len(files) and
            all(str(x["generation"]).isdigit() and x["bytes"]>0 and len(x["sha256"])==64 and x["full_generation_readback_verified"] for x in files),
            "Reference generation, size, checksum or complete readback is absent in "+name)
    sizes={"ORIGINAL-REFERENCES.json":(6,382853),"STUDY-REFERENCES.json":(3,34660771)}
    require((len(files),sum(x["bytes"] for x in files))==sizes[name],"Changed qualified software or study GCS reference set")
    return {"objects":len(files),"verified_bytes":sum(x["bytes"] for x in files)}


def check_runtime():
    r=read("ORIGINAL-RUNTIME.json")
    env=r["installations"]
    require(r["status"]=="PASS" and r["source_unchanged"] and r["upstream_revision"]==REVISION and r["version"]=="0.1.5"
            and env["current"]["R"]=="4.6.2" and env["historical_prior"]["R"]=="4.0.5"
            and all(e["packages"]["hdp"]=="0.1.5" for e in env.values())
            and r["license"]["sha256"]=="b96eade9363e8da173a4ee547af4676de831b2166a8d3253aa2a53d69aabecb6",
            "Current and historical original setup, source digest or license record changed")
    return {"revision":REVISION,"R_versions":{k:e["R"] for k,e in env.items()},"source_archive":r["source_archive"],
            "license":r["license"],"compatibility":r["compatibility"]}


def check_original():
    d=read("ORIGINAL-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["original_revision"]==REVISION and d["version"]=="0.1.5"
            and set(d["cases"])=={"denovo","prior","precomputed","lung","single","state"},"Missing original de novo, prior, single, preactivation or archived-chain control")
    for case,r in d["cases"].items():
        n=r["signals"]+1
        require(r["category_count"]==96 and n>1 and r["draws"]>=2 and r["chains"]>=1 and
                r["category_tensor_entries"]==96*n*r["draws"] and r["dp_tensor_entries"]==r["node_count"]*n*r["draws"] and
                r["category_distribution_max_abs_error"]<=2e-14 and r["dp_distribution_max_abs_error"]<=2e-14 and
                r["retained_rows"]>0 and r["likelihood_rows"]>0,"Incomplete posterior states, counts or numeric comparisons for "+case)
    metrics=d["cases"]
    require(metrics["precomputed"]["draws"]==metrics["lung"]["draws"]==200 and metrics["single"]["draws"]==50
            and metrics["precomputed"]["signals"]==10 and metrics["lung"]["signals"]==8,
            "Archive-based comparison must include every original retained draw")
    e=d["boundaries"]
    require(e["naive_equal_data"]=={"input_rows":4,"intended_items":8,"literal_original_items":4} and e["packaged_equal_items_per_chain"]==8
            and e["sample_original_full_histories_and_observations_equal"] and e["single_chain_warning"]
            and (e["mismatched_saved_chains_exit"],e["current_R_fresh_prior_exit"],e["equal_rounded_prior_guard_exit"])==(2,3,2)
            and (e["equal_rounded_prior_intended"],e["equal_rounded_prior_stored_by_source"])==(10,2),
            "Source data loss, source prior incompatibility or single-chain warning omitted from qualification")
    return {"cases":metrics,"boundaries":e,"runtime":check_runtime()}


def check_study():
    d=read("STUDY-COMPARISON.json")
    p,q=d["P036"],d["P146"]
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and p["status"]=="PASS" and p["jar_sha256"]==PRODUCER
            and p["native_exit"]==0 and p["original_vs_native_values"]==258048 and p["original_vs_native_max_abs_error"]<1e-12,
            "Direct notebook and native per-mutation probabilities must match at all reported event axes")
    cond,excluded=p["conditional_on_named_components"],p["inferred_unassigned"]
    require((cond["values"],cond["above_1e_minus_9"])==(2518864,0) and cond["max_abs_error"]<1e-12 and
            p["native_vs_published_values_above_1e_minus_9"]>0 and max(p["published_named_probability_mass_range"])<1
            and excluded["held_out_raw_values"]==2495424 and excluded["held_out_rows"]==155964
            and excluded["held_out_max_abs_error"]<2e-14 and excluded["fit_sample_context_pairs"]==excluded["categories"]==96,
            "Conditional probabilities, missing unassigned mass and independently held-out raw validation must remain distinct")
    sample=p["bounded_SBS_sampler"]
    require((sample["samples"],sample["modeled_SBS"],sample["nodes"],sample["draws_per_chain"],sample["chains"])
            ==(156,157429,204,4,2) and sample["original_and_packaged_chains_identical"] and sample["all_slots_equal_per_chain"]==15,"The bounded original P036 chain replay must retain its actual observations and sampling depth")
    require((q["study_chains"],q["posterior_draws"],q["nodes"],q["categories"],q["workspace_mutations"],q["branches_in_workspace"],q["patients_in_workspace"])
            ==(20,2000,182,96,103301,152,16) and (q["extracted_columns"],q["published_spectra"],q["published_clone_ids_in_workspace"])==(8,10,63),
            "Archived chain and independently published spectrum populations must remain distinct")
    for t in q["direct_and_packaged"].values():
        require(t["valid_draw_counts_equal"] and t["labels_equal"] and t["direct_R_vs_adapter_means"]["max_abs_error"]<1e-12
                and t["adapter_vs_native_means_and_intervals"]["max_abs_error"]<1e-12,"A real P146 component or exposure differs")
    figure=q["public_figure_checks"]
    require(figure["ED3_clone_rows"]==1139 and all(figure[k]["categories_different_at_1e_minus_12"]==96 and
            .00715<figure[k]["max_abs_error"]<.00716 for k in ("psoralen_ED2_vs_table5","psoralen_ED2_vs_mendeley"))
            and figure["psoralen_table5_vs_mendeley"]["categories_different_at_1e_minus_12"]==0,"P146 source-to-source differences changed")
    for label,joined in (("Source Data Fig 2a",1139),("Supplementary Table 3",1139),("Mendeley v1",343)):
        row=figure["ED3_clone_burdens"][label]
        require(row["matched_clones"]==joined and row["values"]==11*joined and row["max_abs_error"]<2e-12,
                "An independent clone-level P146 source no longer matches the reported burdens")
    return {"P036":p,"P146":q}


def qualify():
    b=check_build()
    native=check_native(PRODUCER)
    orig=check_original()
    study=check_study()
    require(all((ROOT/DIR/k).is_file() for k in ("PAPERS.md","WORKFLOW.md","NATIVE.md")),"Missing methods, native or paper guide")
    return {"jar_sha256":PRODUCER,"jar_bytes":b["jar_bytes"],"source_commit":b["source_commit"],"source_sha256":b["source_sha256"],
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,
            "original_source_commit":REVISION,"native_posterior_controls":native,"original_scientific_controls":orig,"study_aggregate_validation":study,
            "original_references":reference_checks("ORIGINAL-REFERENCES.json"),"study_references":reference_checks("STUDY-REFERENCES.json"),
            "evidence_sha256":{n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize the hdp R package next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + " ".join(PAPER_NOTES.values()) + " " + ACTION + " [Commands](hdp/WORKFLOW.md) · [Study evidence](hdp/PAPERS.md)"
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
            "Prior hdp labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {e["sha256"] for e in role["paragraphs"]}, "Original methods anchor changed")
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
    summary.update(current_effective_registry=REGISTRY, hdp_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_hdp(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_hdp(papers) == without_hdp(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("hdp mutational signature inference", counts, DETAIL + " " + " ".join(PAPER_NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public hdp evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied hdp roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
