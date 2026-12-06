"""Qualify the snpAD ancient human genotype calls and the fixed paper corpus."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import ampliconseq_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="17c38c4f898f7aaf16e31a73da43c0b3c77e3991"
DIR="docs/literature/snpad/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/snpad/WORKFLOW.md","src/main/java/org/jlinalg/cli/SnpAdCli.java"
TOOL,NOTICE="snpad","snpad-notice"
NATIVE=["snpad "+op for op in ("call","filter-calls","heterozygosity")]
UPSTREAM=["snpad "+op for op in ("prepare-original","join-original","fit-original","call-original")]
COMMANDS=NATIVE+UPSTREAM
PRODUCER="75e88fa9e8373548f7d30e265b00d2290f37745bfc1415313ffa3cc9d35395d6"
IMPLEMENTATION="8357fb0d635d2b485b425d370912e50ab6a10eda"
CALL_PRODUCER="05beea473cf8d8ab2b0542e908638713d7fddcdeedfaf425065cb28793edeaec"
CALL_SOURCE="fb280619b614978f28b4ebba04b975efd115cd51"
CALL_BUILD_RECORD="3d70d95528f656911dfb88803483ab485fadaf39"
RELEASE_SHA="9f068b5bfccd5f10b579d57ef56336e60e504b8304564d8808e9ca7b5802d371"
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","NATIVE-COMPARISON.json","ORIGINAL-RUNTIME.json",
          "ORIGINAL-DIAGNOSTICS.json","ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json","STUDY-GUARD-RECHECK.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java calls diploid genotypes from strand-specific observations, fitted substitution matrices and genotype priors, "
        "filters VCF records and summarizes heterozygosity. The original 0.3.11 workflow prepares observations from indexed alignments, "
        "joins read groups, estimates error profiles and priors, and calls genotypes. On 99,479 Vindija sites the native ordinary and GL VCFs matched the original byte for byte. All 68,859 shared historical genotypes and depths matched, while genotype quality matched on 15 sites.")
ACTION=("Match error-profile IDs and genotype priors to the same sample and reference. Choose the quality and depth fields used by the study. "
        "The original GL branch assigns AA unit prior and can change the genotype. SKIP3 identifies a missing input or runtime. "
        "FAIL2 identifies an invalid model, an undefined posterior or an upstream failure.")
METHODS={
    "P025":("Estimated error rates and genotype frequencies per chromosome with snpAD 0.3.11 and called diploid genotypes on two high-coverage ancient genomes.","Ancient diploid genotype estimation and calling"),
    "P045":("Called diploid genotypes by chromosome, then applied 35-base mappability, depth and quality filters for whole-genome analyses.","Ancient diploid genotype calling and downstream filtering")}
PAPER_NOTES={"P025":"All 59 numerical P025 diploid genotypes printed for 31 loci matched the regional calculation. Three published genotypes were missing. For the separate Vindija comparison, the masked chromosome 22 archive yielded 3,818 heterozygotes among 19,636,250 calls. The paper reports 3,232 among 17,487,229. Reproducing its denominator requires the original site intersection.","P045":"Across six P045 alignments, 73 of 73 reported numeric entries had the same most-supported allele set and 69 had identical base counts. Choosing site QUAL or genotype GQ retained 167,101 or 167,111 regional calls, with 326 heterozygotes in each. The deposit supplies pseudohaploid genotypes. Historical whole-genome diploid calls remain unavailable."}
PRIORITY=("**Prioritize ggraph 2.1.0 for human regulatory networks next.** P032 visualized connections among differentially expressed T-cell genes. "
          "P100 drew liver regulatory networks with an igraph Fruchterman–Reingold layout and edges weighted by importance. "
          "Use the authors’ graph tables and plotting scripts to verify node and edge membership, layout and aesthetic mappings. "
          "Both 2.1.0 author workflows are available for testing. Higher-frequency families still require the licensed MaxQuant archive (6 papers), the original Guppy basecaller (5), a compatible DRAGEN runtime (4), or a pinned ColabFold wrapper and backend with comparable results (4). [P032](https://doi.org/10.1038/s41586-024-08314-y) · [P100](https://doi.org/10.1038/s41588-025-02407-8) · [ggraph 2.1.0 source](https://github.com/thomasp85/ggraph/tree/v2.1.0)")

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
    from snpad.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    r=audit(cache)
    require(r==read("PAPERS-SOURCE-ROLES.json") and r["articles_checked"]==250 and set(r["applied"])==set(METHODS),
            "Original snpAD roles must reproduce from all 250 frozen articles")
    return r




def check_native(producer):
    d=read("NATIVE-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==producer and d["source_archive_sha256"]==RELEASE_SHA
            and d["original_version"]=="0.3.11","Native caller must be compared to the archived release")
    for name,cases in d["cases"].items():
        require(name in ("synthetic","vindija") and set(cases)=={"standard","reference_bias","gl","log_posterior"},
                "Require independent original comparisons across each caller mode")
        sites,observations=(99479,2887760) if name=="vindija" else (251,None)
        for mode,r in cases.items():
            require(r["sites"]==sites and (observations is None or r["observations"]==observations)
                    and r["all_nonlog_fields_exact"] and r["phred_or_log_posterior_values"]==10*sites
                    and r["likelihood_values"]==(10*sites if mode=="gl" else 0)
                    and r["all_log_posteriors_within_tolerance"],"Incomplete native VCF field comparison: "+name+"/"+mode)
            if mode!="log_posterior":
                require(r["completely_byte_identical"],"Ordinary integer, strand, GL, header or ordering fields differ")
    require(set(d["cases"])=={"synthetic","vindija"} and d["zero_prior_original_exit"]==1 and d["zero_prior_native_exit"]==2
            and d["all_impossible_native_exit"]==2 and d["all_impossible_original_exit"]==0
            and d["all_impossible_original_qual"]=="9223372036854775808" and not d["all_impossible_native_vcf_published"]
            and d["replaced_zero_priors"]["completely_byte_identical"],"Missing zero-prior and impossible posterior controls")
    return d["cases"]


def check_build():
    b=read("BUILD.json")
    require(b["status"]=="PASS" and b["hosted_actions_used"] is False and b["jar_sha256"]==PRODUCER and b["jar_bytes"]==251050742,
            "Require an identified, locally tested producer")
    commit=b["tested_implementation_commit"]
    require(commit==IMPLEMENTATION and len(b["windows_checks"])==8 and set(b["packaged_commands"])=={x.split()[1] for x in COMMANDS},
            "Require immutable implementation and all seven declared entry points")
    tests=b["unit_and_regression_test_counts"]
    require(tests["org.jlinalg.cli.SnpAdNativeTest"]==4 and tests["org.jlinalg.cli.SnpAdWorkflowTest"]==6,
            "Require original-bound calling and entry-point regressions")
    java=["SnpAdNative","SnpAdNativeVcf","SnpAdCli","SnpAdOriginal","SnpAdVcf","JLinAlgCli"]
    resources=[k for k in b["verified_packaged_entries"] if k.startswith("org/jlinalg/snpad/")]
    names=["src/main/java/org/jlinalg/cli/"+k+".java" for k in java]
    names+=["src/main/resources/"+k for k in resources]
    names+=["src/test/java/org/jlinalg/cli/"+k.rsplit(".",1)[-1]+".java" for k in tests]
    hashes={k:sha(subprocess.check_output(["git","cat-file","blob",commit+":"+k],cwd=ROOT)) for k in names}
    entries=b["verified_packaged_entries"]
    require(all("org/jlinalg/cli/"+k+".class" in entries for k in java) and len(resources)>=2 and
            all(entries[r]==hashes["src/main/resources/"+r] for r in resources),"Packaged classes or resource identity changed")
    predecessor=json.loads(subprocess.check_output(["git","cat-file","blob",CALL_BUILD_RECORD+":"+DIR+"BUILD.json"],cwd=ROOT))
    require(predecessor["jar_sha256"]==CALL_PRODUCER and predecessor["tested_implementation_commit"]==CALL_SOURCE,
            "Missing original scientific validation producer")
    stable={name:digest for name,digest in predecessor["verified_packaged_entries"].items()
            if "SnpAdNative" in name or "SnpAdOriginal" in name or name.startswith("org/jlinalg/snpad/")}
    require(stable and all(entries[name]==digest for name,digest in stable.items()),
            "Native caller or original runtime binding differs from its independently qualified producer")
    previous=b["prior_producer"]
    require(previous["jar_sha256"]==CALL_PRODUCER and previous["tested_implementation_commit"]==CALL_SOURCE and
            set(stable).issubset(previous["unchanged_package_entries"]) and len(entries)==14 and
            "org/jlinalg/cli/SnpAdVcf.class" in previous["changed_or_added_entries"] and
            "org/jlinalg/cli/SnpAdCli.class" in previous["changed_or_added_entries"],
            "The producer update must distinguish the VCF guards from the unchanged caller")
    return dict(b,source_sha256=hashes)

def check_original(producer):
    runtime=read("ORIGINAL-RUNTIME.json")
    require(runtime["status"]=="PASS" and runtime["archive_sha256"]==RELEASE_SHA and runtime["archive_bytes"]==43836
            and runtime["release"]=="0.3.11" and set(runtime["binary_sha256"])=={"Bam2snpAD","snpAD","snpADCall","snpADjoin"}
            and runtime["source_files_verified"]==45 and runtime["provenance"]["default_hostname_verification"]
            and not runtime["provenance"]["partial_chain_enabled"],"Unverified source archive, original binary, or TLS chain")
    d=read("ORIGINAL-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==producer and d["release"]=="0.3.11",
            "Genuine adapter and native producers must agree")
    c=d["cases"]
    require(set(c)=={"full_prepare","joint_fit","full_calls","partition0","partition1","join_libraries","fast_joint",
                     "bias_joint","single_pass","gl","pplog"},"Require all eleven original scientific paths")
    for name,r in c.items():
        require(r["direct_exit"]==r["packaged_exit"]==0 and all(f["bytes"]>0 and f["equal"] for f in r["files"].values()),
                "Original or registered data changed in "+name)
        if "priors_compared" in r:
            require(r["priors_compared"]==10 and r["prior_max_absolute_difference"]==0,"Fitted priors differ: "+name)
        if "error_cells_compared" in r:
            require(r["error_max_absolute_difference"]==0 and r["error_cells_compared"]>0,"Fitted emissions differ: "+name)
    require(c["joint_fit"]["error_cells_compared"]==496 and c["full_prepare"]["metrics"]=={"output_sites":99479,"observations":2887760}
            and c["full_calls"]["metrics"]["calls"]==99479 and c["bias_joint"]["reference_bias_absolute_difference"]==0
            and c["single_pass"]["warnings"],"Authentic observed read count or source-specific fit scope changed")
    historical=d["historical_vcf"]
    require(historical["shared_positions"]==historical["genotypes_equal"]==historical["equal_depth"]==68859
            and historical["equal_genotype_quality"]==15 and historical["gq_median_absolute_difference"]==7
            and historical["equal_complete_posterior_vectors"]==0,"Retain historical model/quality differences")
    diagnostics=read("ORIGINAL-DIAGNOSTICS.json")
    require(diagnostics["status"]=="PASS" and diagnostics["jar_sha256"]==producer,"Unbound process diagnostics")
    e=diagnostics["cases"]
    require(e["zero_prior"]["exit"]==e["impossible_model"]["exit"]==e["cross_chromosome_join"]["exit"]==2
            and e["missing_runtime"]["exit"]==3 and e["single_pass_with_errors"]["direct_exit"]!=0
            and e["impossible_model"]["unsigned_sentinel_observed"] and e["cross_chromosome_join"]["original_output_rows"]==2
            and all(s["prominent_warning"] and not s["scientific_outputs"] for s in e.values() if "exit" in s),
            "Missing scientific failure or missing-runtime controls")
    return dict(acquisition=d["acquisition"],tested_cases=list(c),historical_vcf=historical,
                original_archive_sha256=RELEASE_SHA,original_executables=runtime["binary_sha256"],
                observed_process_diagnostics=e)


def references(name):
    r=read(name)
    rows=r["objects"]
    require(r["status"]=="PASS" and len(rows)>0 and len({o["uri"] for o in rows})==len(rows) and
            all(o["bytes"]>0 and len(o["sha256"])==64 and str(o["generation"]).isdigit() and o["full_generation_readback_verified"] for o in rows),
            "Missing generation-specific full byte verification: "+name)
    return dict(objects=len(rows),verified_bytes=sum(o["bytes"] for o in rows))

def check_study(producer):
    d=read("STUDY-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==producer and d["articles_checked"]==250,
            "Study comparison must identify its actual scientific producer")
    require(set(d["read_evidence"])==set(METHODS) and set(d["regional"])==set(METHODS),
            "Missing one of the two primary ancient DNA applications")
    regional={}
    for paper, expected_count in (("P025",2),("P045",1)):
        cases=d["regional"][paper]
        require(len(cases)==expected_count,"Unexpected number of independent regional study recalculations: "+paper)
        for r in cases:
            c=r["caller"]
            require(c["sites"]>0 and c["GT_exact"]==c["DP_exact"]==c["sites"],
                    "Some study-region allele calls or depths differ: "+paper)
            require(r["filters"] and all(f["native_summary_matches"] and f["selected_rows_match_bcftools"]
                                     and 0<=f["heterozygous"]<=f["called_diploid"]<=f["retained"] for f in r["filters"]),
                    "Study filter or diploid denominator disagrees with its independent calculation: "+paper)
        regional[paper]={"regions_checked":len(cases),"sites_compared":[r["caller"]["sites"] for r in cases]}
    printed=d["p025_printed_genotypes"]
    require((printed["sample_sites"],printed["publisher_reported"],printed["reported_GT_exact"],
             printed["publisher_missing"],printed["native_original_records_exact"])==(62,59,59,3,62),
            "All originally printed numerical genotypes and true missing entries must be accounted for")
    require(sorted(regional["P025"]["sites_compared"])==[186797,187371] and regional["P045"]["sites_compared"]==[189789],
            "Genuine study regions have changed")
    comparative=d["comparative_vindija"]
    require(comparative["published_total"]==17487229 and comparative["published_heterozygous"]==3232,
            "Published whole-chromosome comparison denominator changed")
    for name,called,hets in (("all",21150949,4750),("masked",19636250,3818)):
        r=comparative[name]
        require(r["entire_native_table_matches"] and r["rows"]-r["missing"]==called and r["heterozygous"]==hets,
                "Vindija independent counts, missing calls or historical masks changed")
    return dict(reconstructed_regions=regional,printed_genotypes=printed,comparative_vindija=comparative)



def qualify():
    build=check_build()
    native=check_native(CALL_PRODUCER)
    original=check_original(CALL_PRODUCER)
    study=check_study(CALL_PRODUCER)
    refs=references("ORIGINAL-REFERENCES.json")
    study_refs=references("STUDY-REFERENCES.json")
    require(refs=={"objects":1,"verified_bytes":10716588} and study_refs=={"objects":2,"verified_bytes":25344945}
            and len(read("STUDY-REFERENCES.json")["publisher_sources"])==9,"Original or publisher reference selection changed")
    recheck=read("STUDY-GUARD-RECHECK.json")
    require(recheck["status"]=="PASS" and recheck["jar_sha256"]==PRODUCER
            and recheck["original_study_producer"]==CALL_PRODUCER and len(recheck["cases"])>=3,
            "Require the complete and regional genotype denominator checks on the revised VCF producer")
    guards={r["case"]:r for r in recheck["cases"]}
    require(set(guards)=={"P025-comparative-Vindija-masked-chr22","P045-regional-site-QUAL","P045-regional-genotype-GQ"}
            and all(r["entire_previous_table_byte_identical"] and r["table_rows"]>=2 for r in guards.values()) and
            (guards["P025-comparative-Vindija-masked-chr22"]["called_diploid"],
             guards["P025-comparative-Vindija-masked-chr22"]["heterozygous"])==(19636250,3818),
            "Revised denominator guard changed a genuine independent scientific table")
    require(all((ROOT/DIR/k).is_file() for k in ("NATIVE.md","ORIGINAL.md","PAPERS.md","WORKFLOW.md")),
            "Missing study or operator guide")
    return dict(jar_sha256=PRODUCER,jar_bytes=build["jar_bytes"],source_commit=IMPLEMENTATION,
                source_sha256=build["source_sha256"],original_archive_sha256=RELEASE_SHA,native_call_and_original_comparison_producer=CALL_PRODUCER,public_commands=COMMANDS,
                native_commands=NATIVE,upstream_commands=UPSTREAM,native_controls=native,
                original_scientific_controls=original,study_aggregate_validation=study,study_guard_recheck=recheck,original_references=refs,
                study_references=study_refs,evidence_sha256={n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize snpAD for ancient human genome genotyping next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + " ".join(PAPER_NOTES.values()) + " " + ACTION + " [Commands](snpad/WORKFLOW.md) · [Study evidence](snpad/PAPERS.md)"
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
            "Prior snpAD labels or family count changed")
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
    summary.update(current_effective_registry=REGISTRY, snpad_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_tool(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_tool(papers) == without_tool(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("snpAD ancient human genotype calling", counts, DETAIL + " " + " ".join(PAPER_NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public snpAD evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied snpAD roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
