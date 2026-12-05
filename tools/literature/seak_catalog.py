"""Admit the SEAK 0.4.3 single-kernel score test for the reviewed rare-variant study."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import deeprvat_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "fbec86f882e1e6219f1151b3b7a152106f4e5ea8"
DIR = "docs/literature/seak/"
QUAL, REGISTRY = DIR+"NATIVE-COMPARISON.json", DIR+"REGISTRY.json"
SOURCE = previous.SOURCE
GUIDE = "literature/seak/NATIVE.md"
NOTICE = "seak-score-tests-notice"
COMMIT = "2d49c3977b22ed26587c864967726ab3bb6ba70e"
ENTRY = "src/main/java/org/jlinalg/cli/SeakNativeStatistics.java"
SCOPE = ("Native SEAK 0.4.3 score tests for quantitative and binary phenotypes with fixed-effect covariates cover weighted linear kernels, "
         "burdens, Davies and saddle probabilities, and quantitative G2 conditioning. The original runtime also supports quantitative kinship models. "
         "Check each test’s method, convergence diagnostics and estimability.")

def totals():
    old=previous.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,missing_labels=old["missing_labels"]-1)

def load(stem):
    return json.loads((ROOT/DIR/(stem+".json")).read_bytes())

def source_roles(papers,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    evidence=json.loads((ROOT/SOURCE).read_bytes())
    pattern=re.compile(evidence["search_patterns"]["seak"],re.I)
    roles=evidence["roles"]["seak"]
    require(set(roles)=={"P154"} and roles["P154"]["version_reported"]=="0.4.3","Paper tool identity changed")
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"],"Frozen paper checksum differs")
        anchors=[]
        for row in paragraphs(ET.fromstring(raw)):
            match=pattern.search(row["match_text"])
            if match:
                anchors.append(dict(paragraph_index=row["paragraph_index"],section=row["section"],matched_text=match[0],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        require(anchors==roles.get(paper["paper_id"],{}).get("named_paragraphs",[]),"Full SEAK role census changed")
    return roles

def verify_receipts():
    build,original,native=load("BUILD"),load("ORIGINAL-PACKAGED"),load("NATIVE-COMPARISON")
    jar=build["jar_sha256"]
    require(len(jar)==64 and original["jar_sha256"]==native["jar_sha256"]==jar and
            original["original_commit"]==native["source_commit"]==COMMIT,"Wrong source or package")
    require(native["status"]=="passed" and native["scoretest_py_sha256"]=="a6f3bb370c530b220b562d0e65f384c1122bdf56bdcdc5537d81d45f93ed00b7"
            and native["original_davies_cpp_sha256"]=="276637108fdf13ea06129b0aa779f387ca84d5c7a25d1b2fac083d2f6dae05a1", "Untested score distribution")
    cases=native["cases"]
    expected={f"{t}.fixed.{mode}.{kernel}" for t in ("quantitative","binary") for kernel in ("linear","burden")
              for mode in (("none","covariate","g2") if t=="quantitative" else ("none","covariate"))}
    require(cases.keys()==expected,"Incomplete fixed-effect control set")
    for name,case in cases.items():
        require(case["sets"]==3 and case["eigenvalues"]==(6 if name.endswith("linear") else 3) and
                case["max_eigenvalue_absolute_difference"] < 1e-8 and case["runs"].keys()=={"auto","davies","saddle"}, "Eigenvalue census differs")
        for run in case["runs"].values():
            require(run["reported"]==run["score_fields"]==run["probabilities"]==3 and
                    max(run["max_absolute_difference"].values())<1e-8,"Fixed-effect original/native numerical comparison differs")
    require(original["tested_scenarios"]==16 and original["set_results_compared"]==144 and
            original["distinct_original_model_set_combinations"]==48 and original["completed_normal_entry_invocations"]==48,
            "Incomplete original fixed/kinship checks")
    verify_study_and_build(jar,build)

def verify_study_and_build(jar,build):
    ref,runtime=load("REFERENCE"),load("CPU-RUNTIME")
    require(ref["tag"]=="v0.4.3" and ref["sha256"]=="5f1e56f4259e1f80aec72262692dcc86dc915d5e6c0bb5fb425a93e678b90355" and
            ref["full_generation_readback"] and runtime["commit"]==COMMIT and runtime["versions"]["seak"]=="0.4.3" and
            runtime["compiled_Davies_binary_identical_between_independent_installs"],"Original archive or original numerical binary differs")
    native=load("NATIVE-COMPARISON")
    checks=native["constructed_edge_controls"]
    require(checks["mean_saddle_undefined"]["expected_exit"]==2 and checks["mean_saddle_undefined"]["source_pvalue"]=="NaN" and
            checks["extreme_davies_fallback"]["native_method"]=="davies-to-saddle" and
            0<checks["extreme_davies_fallback"]["source_pvalue"]<1e-20 and
            all(c["matched_original"] and c["warning_file_present"] for c in checks.values()),"Missing original extreme/undefined tails")
    require(build["skipped"]==0 and build["targeted_tests_passed"]=={"org.jlinalg.cli.SeakCliTest":7,"org.jlinalg.cli.SeakNativeStatisticsTest":6}
            and set(build["help_commands"])=={"test","test-native"} and "META-INF/licenses/SEAK-Davies.txt" in build["packaged_resources_sha256"],
            "Incomplete build, tests or binary distribution notice")
    expected_codes={"missing-original-runtime":3,"native-kinship":3,"unsupported-binary-g2":2,"zero-residual-df":2,"missing-scores":3}
    for key,code in expected_codes.items():
        case=build["recovery_controls"][key]
        require(case["exit"]==code and case["warning_in_terminal_and_report"] and case["unreportable_table_retained"]==(key=="zero-residual-df"),
                "Recovery behavior changed: "+key)
    original=load("ORIGINAL-PACKAGED")
    require(max(original["maximum_absolute_difference"].values())<1e-10 and set(original["methods"])=={"auto","davies","saddle"}
            and original["bridge_sha256"]==build["bridge_sha256"],"Original comparison exceeds tolerance or bridge differs")
    edge=load("EDGE-CONTROLS")
    require(edge["jar_sha256"]==jar and edge["original_quantitative"]["strong"]["method"]=="davies-to-saddle" and
            edge["original_quantitative"]["one-carrier"]["method"]=="singleton-chi2" and
            edge["all_logistic_nulls_failed"]["exit"]==2 and edge["all_logistic_nulls_failed"]["reported"]==0,
            "Missing unreportable, rare-carrier or fallback evidence")
    interop=load("DEEPRVAT-INTEROP")
    require(interop["jar_sha256"]==jar and set(interop["comparisons"])=={"source-test","source-test-native","java-test","java-test-native"} and
            all(v["set_rows"]==6 and max(v["maximum_absolute_difference_bundle_vs_tsv"])==0 for v in interop["comparisons"].values()),
            "Loss of interoperability with published DeepRVAT model outputs")
    study=load("STUDIES-COMPARISON")
    require(study["qualified_jar_sha256"]==jar and study["source_version"]=="0.4.3" and study["source_commit"]==COMMIT
            and len(study["cases"])==20,"Original and native public observational tests incomplete")
    for case in study["cases"]:
        require(case["source_status"]=="reported" and case["engines"].keys()=={"original","native"} and
                all(e["status"]=="reported" and "p_value" in e["absolute_differences"] for e in case["engines"].values()),
                "A public study model or its numerical comparison is missing")
    require(Counter(c["trait"] for c in study["cases"])=={"quantitative":18,"binary":2}
            and len({s["dataset"] for s in study["cases"]})==4
            and all(s["n_samples"]==91 for s in study["cases"] if s["trait"]=="quantitative")
            and study["asthma_country_diagnostic"]["source_warning_count"]>0
            and study["asthma_country_diagnostic"]["single_outcome_country_strata"]>0,"Public controls or original rejected design differs")
    required_counts={"p_value":20,"statistic":20,"beta":6,"variance":6}
    require(all(study["comparisons"][name]==required_counts for name in ("original","native")) and
            max(study["maximum_absolute_difference"]["original"].values())==0 and study["maximum_absolute_difference"]["native"]["p_value"]<1e-12
            and study["maximum_absolute_difference"]["native"]["statistic"]<2e-8 and
            all(c["n_samples"]==1550 for c in study["cases"] if c["trait"]=="binary"),"Study numerical coverage differs")
    refs=load("STUDIES-REFERENCES")["files"]
    require(len(refs)==8 and all(len(v["sha256"])==64 and v["bytes"]>0 for v in refs.values()),"Published study input inventory differs")
    manuscript=load("STUDIES-P154")
    require(manuscript["study"]=="P154" and manuscript["gene_trait_rows"]==352 and manuscript["conditional_p_values_present"]==349
            and manuscript["discoveries"]=={"model_training_traits":272,"additional_traits":80},
            "P154 original discovery or conditional availability differs")

def transition(cache):
    verify_receipts()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
            for n in [*META,SUMS,previous.REGISTRY,HANDOVER]}
    keys=[*META[:3],META[7]]
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*keys,previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"DeepRVAT predecessor differs")
    roles=source_roles(papers,cache)
    item,=[t for t in tools if t["id"]=="seak"]
    definition,=[d for d in registry if d["id"]=="seak"]
    require(definition["current_coverage"]==item["implementation_status"]=="missing" and item["papers"]==["P154"],"Unexpected prior SEAK scope")
    definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    item.update(definition,implementation_status=definition["current_coverage"],implementation_scope=SCOPE,implementation_source=ENTRY,
                current_documentation="docs/"+GUIDE,current_qualification=QUAL,original_component_commands=["seak test"],
                original_component_qualification=DIR+"ORIGINAL-PACKAGED.json",original_component_family_credit=0,
                study_qualification=DIR+"STUDIES-COMPARISON.json",source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0,
                validation_note="Source-provided PLINK controls, public observational inputs and independent published aggregate checks. "
                                "The UK Biobank individual-level fits require controlled access.")
    p,=[p for p in papers if p["paper_id"]=="P154"]
    u,=[v for v in p["tools"] if v["tool_id"]=="seak"]
    r,=[v for v in ledger["reviews"] if v["tool_id"]=="seak" and v["pmcid"]==p["pmcid"]]
    for entry in (u,r):
        require(entry["use_summary"]==roles["P154"]["use_summary"] and
                entry["evidence_paragraph_sha256"]==roles["P154"]["primary"]["paragraph_sha256"], "P154 primary attribution differs")
        entry.update(current_implementation_qualification=QUAL,implementation_scope_note=SCOPE)
    expected=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(counts),seak_qualification=QUAL)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"],native=expected["native"],
              including_existing_adapters=expected["scoped_families"]+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==expected,"Updated SEAK census differs")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("SEAK rare-variant score tests",f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} "
        f"validated families ({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
        f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
        SCOPE,"Review per-set status and warnings. Use fixed covariates for the P154 conditional design. Native scoring requires unrelated samples. "
        "Use the original quantitative two-kernel model when a kinship adjustment is needed.",GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,roles)],None,notice))
    text=before[HANDOVER].decode()
    for old,new in (("**285 tool families**","**286 tool families**"),("62 native Java families","63 native Java families"),
                ("206 missing labels","205 missing labels"),("](deeprvat/REGISTRY.json)","](seak/REGISTRY.json)")):
        require(text.count(old)==1,"Handover census differs")
        text=text.replace(old,new)
    old,=[p for p in text.split("\n\n") if p.startswith("SEAK 0.4.3 is the next GWAS priority.")]
    new=("SEAK 0.4.3 now runs quantitative and binary gene-score tests in Java. The original CPU implementation also handles quantitative kinship models. "
         "P154 used fixed conditional covariates and tested gene scores using both SEAK and REGENIE. Supplementary Table 6 contains 352 SEAK discoveries across quantitative traits and 349 reported conditional probabilities. The available tables support a "
         "published aggregate comparison. [Native methods](seak/NATIVE.md) · [Study and observational controls](seak/STUDIES.md)\n\n"
         "SnapATAC2 is next. For P043, the authors report SnapATAC2 ≤2.4.0. Use fragments from before doublet filtering to check the published 0.08 expected doublet rate and 0.5 score cutoff. The released cell matrices already exclude called doublets. For P099, use the reported EasySci-ATAC release 1.99.99.3 and verify preprocessing separately from scJoint annotation. P192 CELLECT follows with the adipose GWAS enrichment comparison in Table S1. [P043 author code](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/README.org) · [P043 data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246791) · [P099 paper](https://doi.org/10.1038/s41588-023-01572-y)")
    after[HANDOVER]=text.replace(old,new).encode()
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    baseline,outputs=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,baseline,outputs,args.apply)
    print(json.dumps(totals(),indent=2))
