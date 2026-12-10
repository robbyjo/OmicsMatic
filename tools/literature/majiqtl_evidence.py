"""Verify P190's MAJIQTL source, distribution, independent numerical controls and study evidence."""
import csv
import io
import json
import subprocess
from pathlib import Path

from scdist_evidence import blobs, sha, valid_sha

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/majiqtl/"
TOOLS = "tools/literature/majiqtl/"
UPSTREAM = "624e75ac6f8a7796b4891bca5e79ae95709314c0"
CODE = "98ac7ce70fddd32a148ad3c58cfeb551df11530c"
JAR = "1de9c67332b55998914f6a041ce20a8ba03bba8d657aa3f60a333677de678a4a"
GENES = "abd0ea0b06d50d9ddaa92a4973e743c03b96e24d35bf23df6343c552fb1902a0"
WINDOW = "5fd229c51e7072864693c7f5dc1a8f5d1a494bd393a324625f2700a248ca1942"
GP = "3e054af878646eaf4b44919e972d4982375aa31c2a7ae3577591bc0e2610eb94"
COMMANDS = {"weighted-test","sgene-fdr","effect-threshold","associate-original","sgene-original"}
DOCS = ("BUILD","NATIVE-QUALIFICATION","ORIGINAL-REFERENCES","ORIGINAL-INSTALLER","ORIGINAL-QUALIFICATION","ORIGINAL-BOUNDARIES",
        "DOWNSTREAM-QUALIFICATION","STUDY-SOURCE-ROLES","STUDY-FIGURES","STUDY-GTEX",
        "STUDY-REFERENCES","STUDY-QUALIFICATION")
DRIVERS = ("native_qualify.py","downstream_compare.py","downstream_reference.R","runtime_install.py",
           "runtime_lock.json","runtime_fixture.py","runtime_qualify.py","runtime_boundaries.py","study_bh.R","study_compare.py",
           "study_figures.py","study_gtex.py","study_references.py","study_roles.py")


def require(ok, msg):
    if not ok:
        raise ValueError("Incomplete MAJIQTL evidence: "+msg)


def readbacks(records, flag):
    seen = set()
    for r in records:
        uri = r["uri"] + "#" + str(r["generation"])
        require(str(r["generation"]).isdecimal() and r["uri"].startswith("gs://") and
                r[flag] is True and uri in r["restore"] and r["bytes"] > 0 and valid_sha(r["sha256"])
                and uri not in seen, "immutable reference "+uri)
        seen.add(uri)
    require(seen, "reference storage")


def check_build(study,build):
    require(build["status"]=="PASS" and build["jar_sha256"]==JAR and build["jar_bytes"]==256104170
            and build["source_commit"]==CODE,
            "tested package")
    source=build["source_commit"]
    gitfiles=build["source_blob_sha256"]
    compiled,_=blobs(source,gitfiles)
    subprocess.run(["git","merge-base","--is-ancestor",source,study],cwd=ROOT,check=True)
    require({p:sha(v) for p,v in compiled.items()}==gitfiles,"compiled Git sources")
    tests={f"org.jlinalg.cli.Majiqtl{k}Test":v for k,v in {"NativeCli":4,"FdrCli":5,"ThresholdCli":3,"OriginalCli":4}.items()}
    groups=build["test_groups"]
    require(set(groups)==set(tests) and sum(groups.values())==build["total_tests"] and
            all(groups[k]>=minimum for k,minimum in tests.items()),"four focused test suites")
    for name,count in groups.items():
        path="src/test/java/"+name.replace(".","/")+".java"
        cases=build["test_cases"][name]
        require(len(set(cases))==len(cases)==count==compiled[path].count(b"@Test") and all(
                n.split("(")[0].encode() in compiled[path] for n in cases),"actual passing cases "+name)
    require(set(build["public_commands"])=={"majiqtl "+c for c in COMMANDS} and
            build["help_and_routing_verified"] and build["unknown_operation_exit"]==2,"five public operations")
    archive=build["packaged_sha256"]
    for n in ["JLinAlgCli","MajiqtlCli","MajiqtlNativeCli","MajiqtlNativeModel","MajiqtlOriginalCli",
              "MajiqtlThresholdCli","MajiqtlFdrCli"]:
        require("src/main/java/org/jlinalg/cli/"+n+".java" in gitfiles and
                "org/jlinalg/cli/"+n+".class" in archive,"packaged "+n)
    require(all(valid_sha(h) for h in archive.values()) and all(
            archive["org/jlinalg/cli/majiqtl/"+n]==gitfiles["src/main/resources/org/jlinalg/cli/majiqtl/"+n]
            for n in ("original.py","source-lock.json")),"packaged authenticated Python bridge")
    return compiled


def check_publication(d,raw):
    role=d["STUDY-SOURCE-ROLES"]
    require(role["frozen_papers"]==250 and role["direct_uses"]==1 and set(role["papers"])=={"P190"}
            and role["paper_version_reported"] is None and role["release_commit"]==UPSTREAM and
            role["separate_MAJIQ_text_only"]==["P181","P223"] and role["papers"]["P190"]["primary"]["sha256"]==
            "aeeedf2d98046bac35acd758d44ccb7d466340c41679e531caaddb88ff933c56","article primary role")
    refs=d["STUDY-REFERENCES"]["objects"]
    readbacks(refs,"full_generation_readback")
    require(len(refs)==4 and any(r["sha256"]==GENES and r["bytes"]==24686 for r in refs),"article and aggregate")
    plots=d["STUDY-FIGURES"]
    require(len(plots["figure_1a"]["rows"])==5 and len(plots["figure_3a"]["rows"])==10 and
            len(plots["figure_s9"]["rows"])==5,"published panels")
    point=next(row for row in plots["figure_3a"]["rows"] if row["fdr"]==.05)
    require((point["lambda_0"]["estimated_sgenes"],point["lambda_5"]["estimated_sgenes"])==
            (5161,5759) and abs(point["relative_gain"]-(5759/5161-1))<1e-12,"figure 3A graphical estimates")
    for row in plots["figure_s9"]["rows"]:
        for label in ("excluding_retention_and_isoforms","all_sgenes"):
            v=row[label]
            require(v["shared"]+v["egene_only"]==row["invariant_egene_total"],"figure S9 printed totals")
    external=d["STUDY-GTEX"]["tissues"]
    require(set(external)=={"Brain_Cerebellum","Heart_Left_Ventricle","Lung","Liver","Whole_Blood"},
            "five independent public GTEx comparisons")
    for tissue,result in external.items():
        panel=result["overlap"]["BH_0_05_at_lambda_7_5"]
        require(panel["author_rows"]==228 and panel["author_distinct_genes"]==211 and
                0<=panel["genes_significant_in_GTEx"]<=panel["genes_tested_by_GTEx"]<=211,
                "external study scope "+tissue)
    contrasts=list(csv.DictReader(io.StringIO(raw[DOC+"STUDY-CHR22-SENSITIVITY.tsv"].decode()),delimiter="\t"))
    require(len(contrasts)==192,"chromosome 22 sensitivity policies")



def check_native(d):
    n=d["NATIVE-QUALIFICATION"]
    require(n["majiqtl_source_commit"]==UPSTREAM and n["original_window2_sha256"]==WINDOW and
            n["original_gp_sha256"]==GP and n["blueprint_prefix_bytes"]==4194304 and
            n["blueprint_prefix_sha256"]=="2b71c94a03554dba26fff172dfb1ac40bb2f3c78c6077e229aa4ceadecc5d76f" and
            n["blueprint_byte_identical_duplicate_source_rows"]==62 and n["matched_draw_seed"]==190031,
            "independent sQTL numeric source and nulls")
    expected={"blueprint-monocyte":(6,360,1000,90,5400),"designed":(4,5,4,60,60)}
    for k,counts in expected.items():
        v=n["cases"][k]
        require(tuple(v[t] for t in ("genes","tested_pairs","source_draws","gene_lambda_checks","bound_checks"))==counts and
                v["lead_labels_matched"]==v["gene_lambda_checks"] and v["max_abs_p_error"]==0 and
                0<=v["max_abs_boundary_error"]<1e-7 and 0<=v["max_abs_margin_error"]<1e-7,k)
    require(n["cases"]["blueprint-monocyte"]["slopes_changing_p"]==84 and
            n["cases"]["blueprint-monocyte"]["off_target_volume"]==0 and
            n["cases"]["designed"]["missing"]==15 and n["cases"]["designed"]["zeros"]==30 and
            n["cases"]["designed"]["off_target_volume"]==45,"genuine weighting, missingness, ties and zeros")


def check_downstream(d,raw):
    q=d["DOWNSTREAM-QUALIFICATION"]
    require((q["author_rows"],q["distinct_gene_ids"],q["adjusted_statistics_compared"],
             q["native_to_fdr_statistics"],q["duplicated_gene_default_exit"])==(385,353,6160,90,2) and
            q["chromosome22_source_sha256"]==GENES and q["complete_input_handoff_sha256"]=={
            "tests.tsv":"92205a8b57f27150e72c5800d47f5048497d2035f4c17414db46dda1be840e6a",
            "draws.tsv":"27c2055aa5ef2614f0b8bc0ad2a3085d0bde8320c04783dc8b195d57ff855b1e",
            "direct-p.tsv":"9752131b8bbe79fa5e86e6ff83d49273ae0333261f827635e88b3615a982489b"},
            "actual chromosome 22 and native to FDR handoffs")
    require(q["original_count_thresholds"]=={k:{"estimated":36} for k in ("0","0.1","0.5")}
            and q["literal_formula_usable_as_significance"] is False and "Love" in q["verified_rule"]
            and q["independent_inputs_sha256"]["R-oracle"]==sha(raw[TOOLS+"downstream_reference.R"]) and
            q["independent_inputs_sha256"]["python-driver"]==sha(raw[TOOLS+"downstream_compare.py"]),
            "36 original count associations and three thresholds")
    retained=raw[DOC+"BLUEPRINT-CONDITIONAL-FDR.tsv"]
    rows=list(csv.DictReader(io.StringIO(retained.decode("utf-8")),delimiter="\t"))
    require(sha(retained)==q["blueprint_conditional_fdr_sha256"] and len(rows)==90 and
            len({r["gene"] for r in rows})==6 and len({(r["gene"],r["column"]) for r in rows})==90,
            "retained six-gene FDR table identity")
    grid={r["column"] for r in rows}
    require(len(grid)==15 and {float(k.removeprefix("lambda_")) for k in grid}==
            {0,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5,7.5,10},"retained FDR weighting grid")
    for col in grid:
        ordered=sorted((r for r in rows if r["column"]==col),key=lambda r:float(r["raw_p"]))
        require(len(ordered)==6,"six measured gene hypotheses "+col)
        adjusted=1.
        for rank in range(6,0,-1):
            row=ordered[rank-1]
            p=float(row["raw_p"])
            adjusted=min(adjusted,p*6/rank)
            require(0<=p<=1 and abs(adjusted-float(row["bh_q"]))<1e-12,"recomputed BH value "+col)
    study=d["STUDY-QUALIFICATION"]
    require((study["source_rows"],study["distinct_gene_ids"],study["distinct_full_rows"],study["ids_repeated_twice"],
             study["additional_identical_full_rows"],study["default_duplicate_exit"])==(385,353,372,32,13,2)
            and study["default_scientific_table_withheld"] and study["released_input_sha256"]==GENES
            and set(study["by_fdr"])=={"0.01","0.05","0.1"} and study["sensitivity_policy_rows"]==192,
            "study data and thresholds")
    for level,v in study["by_fdr"].items():
        require(all(v[t]==6160 for t in ("raw_values_compared","q_values_compared","decisions_compared",
                "source_metadata_rows_matched")) and v["mismatched_decisions"]==0 and
                all(0<=v[t]<1e-9 for t in ("maximum_absolute_raw_p_difference","maximum_absolute_bh_difference",
                "maximum_absolute_lead_p_difference")) and len(v["summary"])==16,"full P/q tables at "+level)
    values={r["column"]:(r["rows"],r["unique"]) for r in study["by_fdr"]["0.05"]["summary"]}
    for case,counts in {"unweighted":(197,179),"lambda_5":(224,207),"lambda_7.5":(228,211)}.items():
        require(values[case]==counts==tuple(q["source_fdr_summary"]["0.05"][case]),"5% FDR "+case)
    require([v["column"] for v in study["by_fdr"]["0.05"]["summary"] if v["co_optimal"]]==["lambda_7.5"],
            "reported optimum of the released chromosome 22 panel")



def check_sources(d,raw):
    refs=d["ORIGINAL-REFERENCES"]
    require(refs["revision"]==UPSTREAM and refs["tags"]==0 and "no standalone license" in refs["software_license"].lower()
            and refs["runtime_lock_sha256"]==sha(raw[TOOLS+"runtime_lock.json"]),"source identity and license scope")
    source=refs["authenticated_upstream_components"]
    require(source==json.loads(raw["src/main/resources/org/jlinalg/cli/majiqtl/source-lock.json"]) and
            len(source)==19 and source["src/sqtl/cis/window2.py"]==WINDOW and
            source["data/example/input/gp_weight_model.pkl"]==GP and all(valid_sha(v) for v in source.values())
            and "src/sqtl/__pycache__/qtltools.cpython-39.pyc" in source,"source and serializer authentication")
    require(len(refs["gcs"])==2 and len(json.loads(raw[TOOLS+"runtime_lock.json"])["packages"])==18,
            "public CPython and dependency references")
    readbacks(refs["gcs"],"full_readback")



def check_original(d,raw):
    q=d["ORIGINAL-QUALIFICATION"]
    require(q["upstream_revision"]==UPSTREAM and q["python"]=="3.9.24" and q["source_bootstrap_draws"]==1000 and
            q["seed_changed_empirical_values"] and q["handoffs"]=={"sgene-fdr":48,"effect-threshold":36},
            "original weighted and association engines")
    cases=q["cases"]
    require(set(cases)=={"psi-gene","count-gene","psi-covariate","psi-two-workers","psi-ss","psi-empty-tss",
                         "psi-missing-gt","psi-null","sgene-seed77","sgene-seed85"} and
            all(v["byte_identical"] and v["named_fields_equal"] and v["matched_samples"]==60 and
                v["columns"]==(24 if name.startswith("sgene-") else 16) for name,v in cases.items()) and
            sum(v["rows"] for v in cases.values())==244 and cases["psi-ss"]["rows"]==22 and
            cases["psi-gene"]["rows"]==cases["count-gene"]["rows"]==36 and cases["psi-empty-tss"]["rows"]==0 and
            cases["sgene-seed77"]["rows"]==cases["sgene-seed85"]["rows"]==3,
            "original shards, seeded replicate runs and intact empty window")
    targets={"count-parent":2,"window-parent":2,"input-parent":2,"unknown-chromosome":2,"covariate-order":2,
             "count-grid":2,"unavailable-source":3,"missing-python":3,"untrusted-gp":3}
    require({k:v["exit"] for k,v in q["errors"].items() if v["no_scientific_output"]}==targets,
            "invalid sources, input compatibility and no-output controls")
    require(set(q["independent_ols_max_abs"])=={"beta","se","t","p"} and all(0<=v<1e-7 for v in
            q["independent_ols_max_abs"].values()),"independent OLS arithmetic")
    extra=d["ORIGINAL-BOUNDARIES"]
    singular=extra["singular"]
    failure=extra["too_many_workers"]
    handoff=extra["raw_psi_handoff"]
    require(singular["source_byte_identical"] and singular["rows"]==36 and singular["unidentified_rows"]==3 and
            singular["source_status"]=="2.0" and failure["direct_exit"]==1 and failure["packaged_exit"]==2 and
            failure["no_scientific_table"] and handoff["source_byte_identical"] and handoff["genes"]==3 and
            handoff["seed"]==77,"three additional original singular, no-result and valid input controls")
    setup=d["ORIGINAL-INSTALLER"]
    require(setup["code_sha256"]==sha(raw[TOOLS+"runtime_install.py"]) and
            setup["lock_sha256"]==sha(raw[TOOLS+"runtime_lock.json"]) and
            set(setup["installs"])=={"offline","online"},"tested runtime installer inputs")
    require(all(run["fresh_python_probe"] and run["versions"]=={
            "python":"3.9.24","numpy":"1.23.5","pandas":"1.5.3","scipy":"1.9.3","sklearn":"0.23.2",
            "statsmodels":"0.13.5","pysam":"0.22.1","cyvcf2":"0.30.28"} for run in setup["installs"].values()),
            "verified original GP-compatible scientific environment")


def verify_evidence(study):
    paths=[DOC+n+".json" for n in DOCS]+[TOOLS+n for n in DRIVERS]
    paths += [DOC+"NATIVE.md",DOC+"ORIGINAL.md",DOC+"PAPERS.md",DOC+"README.md",
              DOC+"STUDY-CHR22-SENSITIVITY.tsv",DOC+"BLUEPRINT-CONDITIONAL-FDR.tsv"]
    raw, ids=blobs(study,paths)
    d={n:json.loads(raw[DOC+n+".json"]) for n in DOCS}
    final=d["BUILD"]
    compiled=check_build(study,final)
    live, liveids=blobs(study,compiled)
    require(all(live[p]==compiled[p] for p in compiled if p.startswith("src/")),"current source matches build")
    raw.update(live)
    ids.update(liveids)
    jar=final["jar_sha256"]
    for n in ("NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","ORIGINAL-BOUNDARIES","DOWNSTREAM-QUALIFICATION","STUDY-QUALIFICATION"):
        require(d[n]["status"]=="PASS" and d[n]["jar_sha256"]==jar,n+" final package")
    for n in ("ORIGINAL-REFERENCES","ORIGINAL-INSTALLER","STUDY-FIGURES","STUDY-GTEX","STUDY-REFERENCES"):
        require(d[n]["status"]=="PASS",n)
    check_sources(d,raw)
    check_publication(d,raw)
    check_native(d)
    check_original(d,raw)
    check_downstream(d,raw)
    return dict(status="PASS",study=study,jar_sha256=jar,evidence_sha256={p:sha(v) for p,v in raw.items()},
                evidence_git_blobs=ids,source_commit=UPSTREAM,jar_source_commit=final["source_commit"],paper_reported_version=None,
                historical_whole_genome_replay=False,example_tissue_identified=False,
                source_genes=353,source_rows=385,independent_measured_pairs=360,
                original_sgene_simulation_draws=1000,posterior_or_clinical_effect_reproduced=False,
                reviewed_study_role="P190 introduced MAJIQTL for sGene discovery with correlated, covariate-weighted hypothesis tests and for splicing effect-size inference using beta-binomial regression. The deposited example and association programs provide separate evidence for weighting, association and false discovery rate calculations.",
                study_summary="The released chromosome 22 table has 385 rows and 353 distinct genes. Independent R comparisons verified all 6,160 hypothesis-by-column records at each of three FDR levels. At 5% FDR, 179 distinct genes were selected by the unweighted column, 207 at lambda 5 and 211 at lambda 7.5. Native calibration matched the original conditional weighting procedure on 360 measured BLUEPRINT summary pairs and 1,000 matched null draws per gene. The tissue of the released chromosome 22 panel, the participants' historical whole-genome fits and clinical effects were not independently established.")
