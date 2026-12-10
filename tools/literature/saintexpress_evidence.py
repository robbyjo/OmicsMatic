"""Check the frozen P032 spectral-count evidence against a supplied immutable Git commit."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/saintexpress/"
ARCHIVE = "5b14c10620194b76712a3d2be53b48ea9c5f526d37f58b6f7f4a1cf1e9f793bd"
BINARIES = {"LINUX":"03b0d5c929bf9634c29fba2d25f13a89c9a7531a3d78e31c7066d4f78fe349a0",
            "WINDOWS":"bff7530721c983d3a14123dc8b5d38b697026485f6e9a3da8d9fed27d9953b2b"}
SOURCE = "0b3f4a408730e44a668deadab1272194472d80e8"
JAR = "94a32523b9f68d5ca176787a53ed5dfb9f10a9d605001d0f409a488c8c687c3f"
NAMES = ["BUILD-QUALIFICATION","TABLE-QUALIFICATION","NATIVE-QUALIFICATION","ORIGINAL-REFERENCES",
         "ORIGINAL-INSTALLER","ORIGINAL-LINUX","ORIGINAL-WINDOWS","STUDY-REFERENCES","STUDY-SOURCE-ROLES",
         "STUDY-DIRECT","STUDY-FIGURE","STUDY-QUALIFICATION","STUDY-SAINTQ-ROLE"]

def need(condition, evidence):
    if not condition:
        raise ValueError("SAINTexpress evidence does not establish " + evidence)

def raw(pin, path):
    need(isinstance(pin,str) and re.fullmatch("[0-9a-f]{40}",pin), "an immutable commit")
    return subprocess.check_output(["git","show",pin+":"+path], cwd=ROOT)

def digest(content):
    return hashlib.sha256(content).hexdigest()

def hashed(value):
    return isinstance(value,str) and re.fullmatch("[0-9a-f]{64}",value) is not None

def build(study, d):
    need(d["source_commit"] == SOURCE and d["jar_sha256"] == JAR and d["jar_bytes"] > 0,"the final distribution")
    subprocess.run(["git","merge-base","--is-ancestor",SOURCE,study],cwd=ROOT,check=True)
    tests = {"org.jlinalg.cli.SaintExpress"+name+"CliTest":count for name,count in [("Native",6),("Original",4),("Tables",5)]}
    need(d["test_groups"] == tests and d["total_tests"] == sum(tests.values()),"focused tests")
    helps = {("--help",),("saintexpress","--help")}
    helps.update(("saintexpress",op,"--help") for op in ("prepare","score","score-original","select"))
    need(set(map(tuple,d["help_commands"])) == helps and d["unknown_operation_exit"]==2,"exposed operations")
    sources = d["source_blob_sha256"]
    stems = {Path(p).stem for p in sources}
    need({"JLinAlgCli","SaintExpressCli","SaintExpressNativeInputs","SaintExpressNativeCli","SaintExpressOriginalCli",
          "SaintExpressPrepareCli","SaintExpressSelectCli","SaintExpressNativeModel","SaintExpressNativeCliTest","SaintExpressOriginalCliTest","SaintExpressTablesCliTest"} <= stems,
         "production code and unit tests")
    for path,sha in sources.items():
        need(hashed(sha) and digest(raw(SOURCE,path)) == sha == digest(raw(study,path)), "compiled source " + path)
    classes = d["packaged_class_sha256"]
    for path in sources:
        if path.startswith("src/main/java/"):
            need(path.removeprefix("src/main/java/").removesuffix(".java")+".class" in classes, "packaged class "+path)
    need(all(hashed(v) for v in classes.values()), "class bytes")

def references(d):
    source = d["ORIGINAL-REFERENCES"]
    need((source["status"],source["release"],source["sha256"],source["generation"],source["bytes"]) ==
         ("PASS","3.6.1",ARCHIVE,"1796929757841481",11921911) and source["full_readback"] is True and
         source["uri"]+"#"+source["generation"] in source["restore"], "exact-generation original archive")
    installer = d["ORIGINAL-INSTALLER"]
    need(installer["status"]=="PASS" and installer["release"]=="3.6.1" and
         digest(raw(installer["driver_commit"],"tools/literature/saintexpress/runtime_install.py"))==installer["installer_sha256"],
         "actual install script")
    for platform,binary in BINARIES.items():
        obj = installer[platform.lower()]["via_local_archive"]
        need(obj["status"]=="PASS" and obj["binary_sha256"]==binary and obj["archive_sha256"]==ARCHIVE
             and obj["engine"]=="SAINTexpress-spc" and obj["version"]=="3.6.1","original installation "+platform)
    linux=installer["linux"]
    need(linux["via_explicit_download"]==linux["via_local_archive"] and
         linux["existing_prefix_rejected"] and linux["wrong_digest_rejected_without_prefix"],"setup recovery")
    study = d["STUDY-REFERENCES"]
    ref = study["reference"]
    need(study["status"] == "PASS" and (ref["generation"],ref["sha256"],ref["bytes"]) ==
         ("1796930108284019","5a9eb9050c7ce0fa0407d93e90f02e16300d8333dc603794690ce6d66fd93af9",380303) and
         ref["member_readbacks"]==len(study["members"])==4 and ref["complete_generation_readback"] and
         ref["uri"]+"#"+ref["generation"] in ref["restore"],"study archive")
    for member,entry in study["members"].items():
        need(entry["bytes"]>0 and hashed(entry["sha256"]),member)

def original(d, platform):
    need(d["status"]=="PASS" and d["version"]=="3.6.1" and d["engine"]=="SAINTexpress-spc" and
         d["jar_sha256"]==JAR and d["binary_sha256"]==BINARIES[platform] and d["archive_sha256"]==ARCHIVE,
         platform+" release identity")
    cases = d["cases"]
    expected = {"default":1666,"target-top1":2821,"control-top2":1191,"frequency-0.15":1666,
                "combined":1292,"known-terms":1666,"known-terms-f015":1666,"controlled":4}
    need(set(cases)==set(expected),platform+" reference cases")
    for key, calls in expected.items():
        c=cases[key]
        need((c["rows"],c["columns"],c["bfdr_at_most_0_05"]) ==
             (4 if key=="controlled" else 5521,17,calls) and c["byte_identical"] and hashed(c["sha256"]),platform+" "+key)
    need(cases["frequency-0.15"]["differing_rows_from_default"]==0 and
         cases["known-terms-f015"]["differing_rows_from_default_frequency_with_same_topology"]==0 and
         cases["known-terms"]["topo_avgp_changed"]==1119 and cases["known-terms"]["nonempty_boosted_by"]==3379,
         platform+" source topology/frequency behavior")
    errors = {"unavailable-engine":3,"intensity-engine":3,"zero-frequency":2,"unit-frequency":2,
              "zero-targets":2,"negative-controls":2,"malformed-topology":2}
    need({k:c["exit"] for k,c in d["negative_controls"].items()}==errors and
         all(c["warning"] and c["scores_absent"] for c in d["negative_controls"].values()) and
         d["direct_invalid_frequency"]=={"exit":0,"scores_absent":True},platform+" original failures")

def tables(d, examples):
    need(d["status"]=="PASS" and d["jar_sha256"]==JAR and d["original_binary_sha256"]==BINARIES["LINUX"] and
         d["original_input_sha256"]==examples, "same example inputs")
    need((d["input_design_runs"],d["input_preys"],d["input_interactions"],d["matched_complete_result_rows"],d["matched_columns"])==
         (44,1207,7855,5521,17) and d["matrix_columns_reversed"] and d["converted_interaction_multiset_identical"],
         "ordered design, observations and all output fields")
    sel=d["selections"]
    need(set(sel)=={"0","0.05","1"} and sel["0.05"]=={"selected":1666,"exactly_at_cutoff":49} and
         sel["1"]["selected"]==5521 and sel["0"]["selected"]==sel["0"]["exactly_at_cutoff"],"inclusive BFDR selections")

def native(d):
    need(d["status"]=="PASS" and d["version"]=="3.6.1" and d["jar_sha256"]==JAR and
         d["upstream_binary_sha256"]==BINARIES["LINUX"] and d["frequency_invariant"],"final native application")
    expected={"tip49","tip49-top","controlled","controlled-frequency"}
    cases=d["cases"]
    need(set(cases)==expected and cases["tip49"]["source_bfdr_at_most_0_05"]==1666 and
         cases["tip49-top"]["source_bfdr_at_most_0_05"]==2143 and sum(c["source_rows"] for c in cases.values())==11066,"native case scope")
    metrics={"AvgP","MaxP","TopoAvgP","TopoMaxP","SaintScore","logOddsScore","FoldChange","BFDR"}
    for key,c in cases.items():
        need(c["source_rows"]==(5521 if key.startswith("tip49") else 12) and c["original_byte_identical"]
             and c["source_rows"]==c["all_identical_rows"] and c["original_sha256"]==c["native_sha256"] and c["exact_count_fields"]
             and (c["source_bfdr_threshold_disagreements"],c["source_bfdr_strict_disagreements"])==(0,0),
             "native reference BFDR decisions and count fields "+key)
        delta=c["printed_max_abs_difference"]
        need(set(delta)==metrics and all(math.isfinite(v) and v==0 for v in delta.values()),
             "all eight original display fields "+key)
        oracle=c["independent_max_abs_difference"]
        need(all(math.isfinite(oracle[field]) and 0<=oracle[field]<1e-8 for field in ("AvgP","MaxP","FoldChange","logOddsScore"))
             and 0<=c["brute_force_bfdr_error"]<1e-11 and math.isfinite(c["closed_form_reference_log_prior_odds"])
             and math.isfinite(c["log_prior_odds"]), "independent likelihood and tie-aware BFDR "+key)
        need(all(c["checks"].values()) and hashed(c["original_sha256"]) and hashed(c["native_sha256"]) and
             all(hashed(v) for v in c["input_sha256"].values()),"end-to-end native execution "+key)
    need(cases["controlled"]["original_sha256"]==cases["controlled-frequency"]["original_sha256"] and
         cases["controlled"]["native_sha256"]==cases["controlled-frequency"]["native_sha256"],"frequency invariance")

def study_results(d):
    quantitative=d["STUDY-SAINTQ-ROLE"]
    need(quantitative["status"]=="PASS" and quantitative["frozen_papers"]==250 and
         len(quantitative["all_xml_hits"]["P029"]["body"])==1 and not quantitative["all_xml_hits"]["P032"]["body"],
         "separate paper use of SAINTq")
    role=d["STUDY-SOURCE-ROLES"]
    need(role["status"]=="PASS" and role["frozen_papers"]==250 and role["direct_uses"]==1 and
         set(role["papers"])=={"P032"} and set(role["full_xml_name_matches"])=={"P032"} and
         role["full_xml_name_matches"]["P032"]["body"]==[role["papers"]["P032"]["primary"]] and
         role["papers"]["P032"]["primary"]["paragraph"]==47 and
         role["papers"]["P032"]["primary"]["sha256"]=="c611ed663da6512cd72637c8ddd52040d20f48ad6291a46c56efb2593c2402a0" and
         role["reported"]["release"]=="3.6.1" and role["reported"]["criterion"]=="BFDR <= 0.05" and
         len(role["unresolved"])>=3,"the reported P032 role and missing historical settings")
    direct=d["STUDY-DIRECT"]
    cases=direct["cases"]
    need(direct["status"]=="MEASURED" and direct["version"]=="3.6.1" and
         (direct["public_rows"],direct["unique_prey"],direct["published_replicates"],direct["published_controls"])==
         (1789,1047,3,3),"public P032 input scope")
    expected={f"{t}-{mode}": diff for t,diff in (("T1",16),("T2",4),("pooled",94))
              for mode in ("keep","omit","top3")}
    expected["pooled-top3"]=101
    need(set(cases)==set(expected),"nine grouping and control choices")
    for key,diff in expected.items():
        c=cases[key]
        need(c["rows"]=={"T1":859,"T2":930,"pooled":1789}[key.split("-")[0]] and
             c["threshold"]["disagreements"]==diff and hashed(c["output_sha256"]),key+" study discrepancy")
    for state,n in (("T1",309),("T2",302)):
        r=direct["rounding_bounds"][state]
        need(r["published"]["outside"]==n and r["software_positive_control"]["outside"]==0 and
             r["published"]["max_violation_after_rounding"]>0,state+" published rounding bounds")
    f=d["STUDY-FIGURE"]
    need(f["status"]=="MEASURED" and f["published"]=={"unique":203,"both_conditions":66,"T1_only":128,"T2_only":9} and
         f["direct_matched"]=={"unique":190,"both_conditions":67,"T1_only":111,"T2_only":12} and
         (f["shared_unique"],f["published_only"],f["direct_only"])==(188,15,2),"Figure 5a union and disagreements")
    q=d["STUDY-QUALIFICATION"]
    need(q["status"]=="MEASURED" and q["release"]=="3.6.1" and q["published_rows"]==1789 and
         q["jar_sha256"]==JAR and q["original_binary_sha256"]==BINARIES["LINUX"] and
         q["published_selection"]=={"T1":{"rows":859,"selected":194,"at_threshold":9},
                                    "T2":{"rows":930,"selected":75,"at_threshold":3}},"packaged study results")
    require_cases={"T1":859,"T2":930,"pooled":1789,"pooled-top3":1789}
    need(set(q["cases"])==set(require_cases),"four packaged study groupings")
    for key,n in require_cases.items():
        c=q["cases"][key]
        need(c["rows"]==n and c["prepared_counts_match"] and c["direct_input_reordering_same_values"] and
             c["original_adapter_list_identical"] and hashed(c["direct_sha256"]) and
             c["direct_sha256"]==c["original_adapter_sha256"]==c["native_sha256"] and c["native_order_equal"] and
             c["native_versus_original"]["threshold"]["disagreements"]==0,"packaged scientific comparison "+key)

def verify_evidence(study):
    prior="docs/literature/msstats/P032-SOURCES.json"
    paths=[DOC+n+".json" for n in NAMES]+[DOC+"PAPERS.md",DOC+"ORIGINAL.md",DOC+"TABLES.md",prior]
    payload={path:raw(study,path) for path in paths}
    refs="".join(study+":"+path+"\n" for path in paths)
    existing=subprocess.check_output(["git","cat-file","--batch-check=%(objectname) %(objecttype)"],cwd=ROOT,input=refs.encode()).decode().splitlines()
    need(len(existing)==len(paths),"all Git evidence blobs")
    blobs={}
    for path, line in zip(paths,existing,strict=True):
        oid,kind=line.split()
        need(kind=="blob" and re.fullmatch("[0-9a-f]{40}|[0-9a-f]{64}",oid),"evidence blob "+path)
        blobs[path]=oid
    need(digest(payload[DOC+"STUDY-SAINTQ-ROLE.json"])=="8f169c37f35720aa87457607b311e0098010da627e250b05cc9b3413c44141cb","confirmed SAINTq source audit")
    d={n:json.loads(payload[DOC+n+".json"]) for n in NAMES}
    build(study,d["BUILD-QUALIFICATION"])
    references(d)
    for system in BINARIES:
        original(d["ORIGINAL-"+system],system)
    expected_inputs=d["ORIGINAL-LINUX"]["example_input_sha256"]
    need(set(expected_inputs)=={"bait.dat","prey.dat","inter.dat"} and
         d["ORIGINAL-WINDOWS"]["example_input_sha256"]==expected_inputs,"cross-platform example identity")
    tables(d["TABLE-QUALIFICATION"],expected_inputs)
    workbooks=json.loads(payload[prior])["aggregate_saint_sources"]
    need(workbooks["shared_keys"]==1789 and workbooks["ordered_keys_identical"] and workbooks["compared_cells"]==32202
         and all(v==0 for v in workbooks["disagreements_by_column"].values()),"both original study workbooks")
    for key in ("journal","zenodo"):
        need(workbooks["sources"][key]["workbook_sha256"]==d["STUDY-REFERENCES"]["members"][key+".xlsx"]["sha256"],
             key+" reported results")
    native(d["NATIVE-QUALIFICATION"])
    study_results(d)
    summary=("P032 reported SAINTexpress 3.6.1 spectral-count scoring of human T-cell pulldowns against IgG controls. "
             "Seven parameterizations of the independent TIP49 public example matched the original on all 5,521 "
             "bait–prey rows on Linux and Windows. The default retained 1,666 rows at BFDR ≤0.05, including 49 at the cutoff. "
             "For 1,789 published P032 rows, separate fits and the published calls differed for 16 resting and "
             "4 stimulated rows. The union across conditions was 203 unique published preys and 190 recalculated, "
             "with 188 shared. The released counts support scoring comparisons; the full historical inputs and "
             "Figure 5a network were unavailable for exact replay.")
    return {"status":"PASS","study":study,"jar_sha256":JAR,"study_summary":summary,
            "evidence_sha256":{path:digest(content) for path,content in sorted(payload.items())},"evidence_git_blobs":blobs,
            "paper_reported_version":"3.6.1","validated_runtime_versions":["3.6.1"],
            "published_p032_rows":1789,"published_unique_selected":203,"recalculated_unique_selected":190,
            "shared_unique_selected":188,"historical_study_scores_reproduced":False}
