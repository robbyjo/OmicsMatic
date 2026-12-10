"""Verify immutable MosCoverY results before changing the frozen 250-paper catalog."""
import json
from pathlib import Path
import subprocess

from scdist_evidence import blobs, sha, valid_sha

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/moscovery/"
TOOLS = "tools/literature/moscovery/"
UPSTREAM = "9244f6760b0a3200ad45389a65798217a05a49dc"
RECEIPTS = ("BUILD","REFERENCE-PREPARATION","PANEL-COMPARISON","NATIVE-QUALIFICATION",
            "ORIGINAL-INSTALLER","ORIGINAL-REFERENCES","ORIGINAL-QUALIFICATION","STUDY-SOURCE-ROLES",
            "STUDY-TABLES","STUDY-LOCUS-OVERLAP","STUDY-REFERENCES","STUDY-QUALIFICATION")
OPS = ("select-targets","match-controls","normalize","estimate","normalize-original","estimate-original")


def require(ok, reason):
    if not ok:
        raise ValueError("Incomplete MosCoverY evidence: "+reason)


def verify_evidence(study):
    raw, ids = blobs(study,[DOC+n+".json" for n in RECEIPTS]+
                     [DOC+n+".md" for n in ("README","NATIVE","ORIGINAL","PAPERS")])
    d = {n:json.loads(raw[DOC+n+".json"]) for n in RECEIPTS}
    build=d["BUILD"]
    jar=build["jar_sha256"]
    require(valid_sha(jar) and build["jar_bytes"]>0 and build["status"]=="PASS","tested JAR")
    src=build["source_commit"]
    subprocess.run(["git","merge-base","--is-ancestor",src,study],cwd=ROOT,check=True)
    compiled,_=blobs(src,build["source_blob_sha256"])
    require({p:sha(v) for p,v in compiled.items()}==build["source_blob_sha256"],"source digests")
    verified,_=blobs(study,[p for p in compiled if p.startswith("src/")])
    require(all(v==compiled[p] for p,v in verified.items()),"study and packaged source")
    require(set(map(tuple,build["help_commands"]))=={("--help",),("moscovery","--help")}|
            {("moscovery",op,"--help") for op in OPS} and build["unknown_operation_exit"]==2,"public dispatch")
    require(build["test_groups"]=={"org.jlinalg.cli.MoscoverNativeCliTest":5,
                                   "org.jlinalg.cli.MoscoverOriginalCliTest":4,
                                   "org.jlinalg.cli.MoscoverPanelTest":3},"focused tests")
    for name in ("PANEL-COMPARISON","NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","STUDY-QUALIFICATION"):
        require(d[name]["jar_sha256"]==jar, "JAR identity in "+name)
    panel=d["PANEL-COMPARISON"]
    require(panel["status"]=="PASS" and panel["genes"]==13 and panel["initial_y_exact_order"]==184 and
            panel["fitted_units"]==46169 and panel["matched_controls_and_pair_memberships"]==18114 and
            panel["eligible_controls"]==45985 and panel["selected_model_rows"]==18298 and
            0<=panel["max_absolute_propensity_difference"]<1e-12 and
            panel["each_unit_coordinates_GC_length_treatment_discard_subclass_verified"], "historical 184-target fit")
    refs=d["REFERENCE-PREPARATION"]["objects"]
    require(len(refs)==7 and all(v["full_generation_readback_verified"] and v["bytes"]>0 and
            v["generation"].isdecimal() and v["crc32c"] and valid_sha(v["sha256"]) for v in refs.values()),"panel references")
    require({k:v["sha256"] for k,v in refs.items()}==panel["archived_inputs_sha256"],"restored panel comparison inputs")
    article=d["STUDY-SOURCE-ROLES"]
    require(article["frozen_papers"]==250 and article["direct_uses"]==1 and set(article["papers"])=={"P216"}
            and article["software_git"]==UPSTREAM and article["papers"]["P216"]["primary"]["paragraph"]==31,"corpus use")
    t=d["STUDY-TABLES"]
    require(t["figure1c_method_totals"]=={"MosCoverY":11897,"PAR-LOY":21462,"mLRRY":11510}
            and t["figure1c_union"]==27372,"published carrier counts")
    p=t["journal_matched_panels"]
    require(len(p)==4 and p["xGen v1"]["interval_rows"]==17204 and
            p["SureSelect v5"]["y_rows"]==215 and len(p["SureSelect v5"]["unmatched_y"])==1,"kit-specific designs")
    require(t["main_text_locus_counts"]=={"binary":[36,50,23],"quantitative":[59,35,38]},"main GWAS counts")
    overlaps=d["STUDY-LOCUS-OVERLAP"]["results"]
    require(all(any(r["radius_bp"]==1000000 and r["observed"]==overlaps[k]["published"]
                    for r in overlaps[k]["windows"]) for k in ("binary","quantitative")),"cross-method lead overlaps")
    installer=d["ORIGINAL-INSTALLER"]
    require(installer["status"]=="PASS" and set(installer["cases"])=={"offline","online","offline_all_dependencies"}
            and all(r["status"]=="PASS" and r["commit"]==UPSTREAM for r in installer["cases"].values()),"independent runtime restoration")
    install,_=blobs(installer["setup_commit"],[TOOLS+"runtime_install.py"])
    require(sha(install[TOOLS+"runtime_install.py"])==installer["installer_sha256"],"installer content")
    originals=d["ORIGINAL-REFERENCES"]
    require(originals["equivalent_files"]==22 and len(originals["dependencies"])==15
            and len(originals["gcs"])==4 and all(v["full_readback"] and valid_sha(v["sha256"])
            for v in originals["gcs"]),"pinned upstream runtime and archive")
    r=d["ORIGINAL-QUALIFICATION"]
    require(r["upstream_commit"]==UPSTREAM and r["status"]=="PASS" and len(r["cases"])>=13
            and len(r["controls"])>=6,"independent original R comparisons and errors")
    n=d["NATIVE-QUALIFICATION"]
    require(n["source_commit"]==UPSTREAM and n["status"]=="PASS" and len(n["cohorts"])>=7
            and len(n["normalizations"])>=8 and n["measured_inputs"] and
            n["normalizations"]["source-panel-controlled"]["y_target_rows"]==173 and
            n["normalizations"]["unmatched-control"]["output_class"]=="NA","independent native comparisons")
    sr=d["STUDY-REFERENCES"]
    require(len(sr["source_objects"])==12 and len(sr["aligned_reference_objects"])==8 and
            all(v["whole_generation_readback"] and valid_sha(v["sha256"]) and v["bytes"]>0
                for v in sr["source_objects"]+sr["aligned_reference_objects"]),"study reference generation readbacks")
    q=d["STUDY-QUALIFICATION"]
    require(q["accession"]=="SRR2962669" and q["first_spot"]==1 and q["last_spot"]==4000000
            and q["source_sra_sha256"]=="77c1587d893615bb2b595bb978d0828500597560fe4d1f152ccb795605c94d38"
            and q["original_mosdepth"]=="0.3.3","independent SureSelect exome")
    coverage=q["full_panel_coverage"]
    require(coverage["compared_all_regions"]==20167 and coverage["nonidentical_region_medians"]==0
            and q["status"]=="PASS","original mosdepth and Java coverage")
    for case,ny,state in (("complete_v5",215,"NA"),("supported_v5",214,"NA"),("positive_denominator_v5",213,"finite")):
        r=q[case]
        require(r["direct_original_native_agree"] and r["score_state"]==state and
                r["y_rows"]==r["per_Y_ratios_compared"]==ny and r["max_absolute_score_difference"]<1e-10,
                "annotated exome normalization "+case)
    require([q[k]["zero_control_median_groups"] for k in ("complete_v5","supported_v5","positive_denominator_v5")]==[1,1,0] and
            q["positive_denominator_v5"]["matched_autosomal_rows"]==19950,"observed zero control medians")
    require(q["complete_v5"]["unsupported_groups"]==[106] and q["supported_v5"]["unsupported_groups"]==[],
            "deposited panel and explicitly filtered sensitivity")
    return dict(status="PASS",study=study,jar_sha256=jar,evidence_sha256={p:sha(v) for p,v in raw.items()},
                evidence_git_blobs=ids,source_release="v1",article_software_version_unreported=True,
                reviewed_study_role="P216 introduced MosCoverY to estimate mosaic loss of chromosome Y from human exome coverage using capture-kit-specific matched autosomal controls and sequencing-batch thresholds.",
                study_summary="Java reproduced the 184 initial xGen targets and all 18,114 historical Y/control memberships. On a separate public SureSelect v5 exome, 20,167 regional medians agreed with mosdepth 0.3.3. Both the 215-target panel and the 214-target panel without the unpaired target returned NA. On this exome the 213 targets with positive matched-control medians yielded matching finite estimates in Java and R. The seven published overlap categories yield 11,897 MosCoverY carriers and a 27,372-person union. Individual UK Biobank, SHCS and TCGA cohort calls require the original inputs.",
                historical_cohort_calls_replayed=False,published_carrier_counts_verified=True,
                initial_panel_pairs_verified=18114,independent_reference_exome_regions=20167)
