"""Verify the immutable P147 LTPI admission and distinguish studied data from software controls."""
import json
from pathlib import Path
import subprocess

from scdist_evidence import blobs, sha, valid_sha, within

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/ltpi/"
TOOLS = "tools/literature/ltpi/"
UPSTREAM = "e12c6ffd3fd447c34643485395babdc0db564619"
ZENODO = "8f9c76dcf068aa0490eb97e262a2d50c46dabb876a54d1907ced3e41d50d43cc"
RINT = "01a0449a8d005ca3fc5731e0276dd9973f51c728d93d1c958e7438e2b67fa81e"
ROLE = "6ce01a6649fbd01683e64a254710bd6df06f673ba0f415d4a6ddbe1f004f8b1e"
OPS = ("quantitative","select","binary-original","quantitative-original","select-original","rank-int")
RECEIPTS = ("BUILD","NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","ORIGINAL-MOMENTS","ORIGINAL-INSTALLER","ORIGINAL-REFERENCES",
            "RANK-QUALIFICATION","STUDY-SOURCE-ROLES","STUDY-ASSETS","STUDY-FIGURE6","STUDY-COMPARISON","STUDY-REFERENCES","STUDY-TABLE19")


def require(condition, reason):
    if not condition:
        raise ValueError("Incomplete LTPI qualification: " + reason)


def check_build(study,b):
    src = b["source_commit"]
    subprocess.run(["git","merge-base","--is-ancestor",src,study],cwd=ROOT,check=True)
    require(valid_sha(b["jar_sha256"]) and b["jar_bytes"]>0 and b["unknown_operation_exit"]==2,"tested distribution")
    groups = {"org.jlinalg.cli.Ltpi"+t+"Test":n for t,n in (("NativeCli",6),("OriginalCli",3),("RankCli",3))}
    require(b["test_groups"]==groups and b["total_tests"]==12 and
            set(map(tuple,b["help_commands"])) == {("--help",),("ltpi","--help")} | {("ltpi",op,"--help") for op in OPS},
            "12 focused tests and six CLI routes")
    names = ("LtpiCli","LtpiNativeCli","LtpiNativeData","LtpiNativeSelection","LtpiNativeQuantitative",
             "LtpiOriginalCli","LtpiRankCli","SpageRandomState","JLinAlgCli")
    paths = b["source_blob_sha256"]
    require(all("src/main/java/org/jlinalg/cli/"+n+".java" in paths and
                "org/jlinalg/cli/"+n+".class" in b["packaged_class_sha256"] for n in names) and
            all(valid_sha(v) for v in b["packaged_class_sha256"].values()) and
            all("src/test/java/"+name.replace(".","/")+".java" in paths for name in groups),
            "packaged implementations, random generator and focused tests")
    code,_ = blobs(src,paths)
    require({p:sha(v) for p,v in code.items()} == paths,"build-time Git source hashes")
    current,_ = blobs(study,set(paths)-{"src/main/java/org/jlinalg/cli/JLinAlgCli.java"})
    require(all(v==code[p] for p,v in current.items()),"study and compiled source equivalence")


def check_restores(objects, count):
    require(len(objects)==count and len({o["uri"] for o in objects})==count,"independent immutable objects")
    for o in objects:
        generation = str(o["generation"])
        require(generation.isdecimal() and o["bytes"]>0 and valid_sha(o["sha256"]) and
                o.get("complete_generation_readback",o.get("full_readback")) is True and
                o["uri"]+"#"+generation in o["restore"],"verified restore "+generation)


def check_runtime(study, refs, installer, driver):
    require(refs["release"]=="1.0" and refs["source_commit"]==UPSTREAM and len(refs["wheels"])==12 and
            len(refs["example_inputs"])==len(refs["production_source"])==5,"archived source and example")
    check_restores(refs["objects"],3)
    archive, = [o for o in refs["objects"] if o["file"]=="LTPI-main.zip"]
    require(archive["sha256"]==ZENODO and archive["bytes"]==99639,"paper-cited release artifact")
    original,_=blobs(installer["installer_commit"],[TOOLS+"runtime_install.py"])
    subprocess.run(["git","merge-base","--is-ancestor",installer["installer_commit"],study],cwd=ROOT,check=True)
    require(sha(driver)==installer["installer_sha256"]==sha(original[TOOLS+"runtime_install.py"]),"source-pinned installer")
    cases=installer["cases"]
    require(set(cases)=={"offline","online"} and cases["offline"]["files"]==cases["online"]["files"],"two restore modes")
    for v in cases.values():
        require(v["status"]=="PASS" and v["release"]=="1.0" and v["source_sha256"]==ZENODO and v["wheels"]==12
                and v["help_exit"]==0 and v["real_selection_identical"] and len(v["files"])==3 and
                v["python_numpy_pandas_scipy_numba_sklearn"]=="3.12.3 1.26.4 2.2.3 1.13.1 0.60.0 1.5.2",
                "restored readable selections with qualified Python and numerical stack")


def check_native(n,refs):
    require(n["source_commit"]==UPSTREAM and n["archive_md5"]=="b55f29137a2a6be15cdf8b78d6933e12" and
            n["source_module_sha256"]==refs["production_source"] and n["quantitative_cases"]==9 and
            n["selection_cases"]==8 and len(n["cases"])==17,"native source and 17 numerical comparisons")
    frozen=n["archived_example_binary_input"]
    require(sha(frozen["configuration_tsv"].encode())==n["release_example_binary_configuration_sha256"] and
            frozen["configuration_tsv"].startswith("CONF\tEG\tG_SE\n") and
            frozen["sample_tsv"].startswith("IID\tLTPI\tCONF\n") and len(frozen["sample_tsv"].splitlines())==8,
            "reproducible fixed binary moments of the seven simulated example rows")
    c=n["cases"]
    require(set(c)=={"release","release-rint","mixed","mixed-env","mixed-env-rint","no-spread","all-missing",
            "negative-eigenvalue","repeated-eigenvalue","release-select","release-saturation","release-nonselected",
            "controlled-select","controlled-saturation","late-grid","first-tie","substring-bounded"},"complete numeric grid")
    for name,v in c.items():
        require(within(v["analytic_max_abs"],0,1e-10),name+" independent numerical oracle")
        if name=="repeated-eigenvalue":
            require(v["source_eigenbasis_boundary"] and v["rows"]==186 and v["finite"]==162 and v["source_max_abs"]>.01 and
                    within(v["historical_basis_vs_original_max_abs"],0,1e-10),"flagged source eigensolver discrepancy")
        else:
            require(within(v["source_max_abs"],0,1e-10),name+" original equivalence")
        if "rows" in v:
            require(v["finite"]+v["unavailable"]==v["rows"] and v["sample_ids_and_configurations_exact"],name+" keyed scores")
        else:
            require(v["ordered_selection_exact"],name+" trait order")
    require(c["no-spread"]["finite"]==0 and c["no-spread"]["rows"]==199 and c["all-missing"]["rows"]==0 and
            c["release"]["rows"]==4 and c["release-rint"]["observed_raw_and_rank"] and
            c["release-nonselected"]["upstream_wrote_selection"] is False and c["late-grid"]["shrinkage"]==.63 and
            0 < n["measured_input_max_mirror_roundoff"] < 1e-14 and
            n["native_failure_controls"]=={"duplicate-IID":2,"missing-BOUT-IID":2,"materially-asymmetric":2},"missingness, shrinkage and user diagnostics")

def check_original(d):
    require(d["version"]=="1.0" and d["upstream_commit"]==UPSTREAM and d["same_seed_identical"] and
            d["different_seed_changes_ghk"],"stochastic binary fit and repeatability")
    cases=d["cases"]
    expected={"release-binary","release-quantitative","release-select","seed-repeat","changed-seed","rank-binary",
              "rank-quantitative","target-only","fit-select","named-target","environment"}
    require(set(cases)==expected and all(c["source_outputs_identical"] for c in cases.values()) and
            cases["release-binary"]["rows"]==7 and cases["release-quantitative"]["rows"]==4 and
            cases["release-select"]["selected_traits"]==["trait_C","trait_A","trait_B"] and
            cases["target-only"]["selected_traits"]==["trait_C"] and not cases["target-only"]["files"],
            "original binary, quantitative, ranked and selected outputs")
    for c in cases.values():
        require(all(valid_sha(v["sha256"]) and v["lines"]>0 for v in c["files"].values()),"compared scientific outputs")
    controls=d["controls"]
    skips={"missing-python","missing-source","changed-source"}
    require(set(controls)==skips|{"target-mismatch","absent-target","missing-prefix","bad-binary-state","upstream-shrink"}
            and all(c["exit"]==(3 if name in skips else 2) and c["no_scientific_output"] for name,c in controls.items())
            and controls["bad-binary-state"]["direct_exit"]==controls["upstream-shrink"]["direct_exit"]==1,
            "eight failure/recovery controls including the archived --shrink error")


def check_study(docs):
    roles=docs["STUDY-SOURCE-ROLES"]
    require((roles["frozen_papers"],roles["direct_uses"],roles["reported_version"])==(250,1,"LTPI 1.0") and
            set(roles["papers"])=={"P147"} and roles["papers"]["P147"]["pmcid"]=="PMC12597826" and
            roles["papers"]["P147"]["primary"]["sha256"]==ROLE and roles["papers"]["P147"]["primary"]["paragraph"]==99
            and len(roles["published_table_2"])==9 and "REGENIE 3.2.2" in roles["use"],"frozen P147 attribution")
    availability = roles["papers"]["P147"]["code_availability"]
    require(availability["sha256"]=="f98464006e559d724dbfff6dc5a0d7394891f1caa4f699203af8ec49b9920b45" and
            availability["version"]=="1.0" and availability["archive_doi"]=="10.5281/zenodo.14531633" and
            availability["repository"]=="https://github.com/cuelee/LTPI/" and availability["section"]=="Code availability",
            "version and archive reported by the authors")
    t=docs["STUDY-TABLE19"]
    require(t["supplement"]=="Supplementary Table 19a" and t["physical_pdf_page"]==55 and
            valid_sha(t["decoded_rgb_sha256"]) and valid_sha(t["pdf_sha256"]) and
            len(t["visually_unconfirmed_scoped_cells"])==6 and
            {(c["disease"],c["method"]):c["printed_count"] for c in t["verified_cells"]}==
            {("Heart_disease","LTPI"):5045,("Heart_disease","PHECODE"):2208,("Stroke","PHECODE"):2,
             ("Prostate_cancer","PHECODE"):2085} and
            all(c["printed_count"]==c["whole_summary_count"] for c in t["verified_cells"]),
            "four independently legible supplementary significant-variant counts")
    archive=docs["STUDY-ASSETS"]
    require(archive["doi"]=="10.5281/zenodo.12796497" and len(archive["files"])==archive["checked_all_headers"]==18
            and set(archive["full_download_diseases"])=={"Heart_disease","Stroke","Breast_cancer","Prostate_cancer","Diabetes"}
            and sum(bool(r.get("sha256")) for r in archive["files"])==archive["full_source_archives"]==10
            and sum(r["gzip_layers"]==2 for r in archive["files"])==2,"verified association-file coverage")
    refs=docs["STUDY-REFERENCES"]
    check_restores(refs["pinned"],13)
    by_name={x["file"]:x for x in refs["pinned"]}
    for a in (r for r in archive["files"] if r.get("sha256")):
        require(by_name[a["file"]]["sha256"]==a["sha256"] and by_name[a["file"]]["bytes"]==a["bytes"],
                "restored full association source " + a["file"])
    figure=docs["STUDY-FIGURE6"]
    panels=figure["panels"]
    require(figure["status"]=="MEASURED" and figure["source_table_rows"]==619 and
            figure["archive_md5"]=="1b4f15ad052a37f746a2f7d9b5f4a9f3" and
            figure["figure_input_sha256"]=="f44c3abea7de7b14ad890393987c1b8151fa2e5d3b0fa3736e7713f31686e776" and
            [(c["method"],c["panel"],c["rows"]) for c in panels]==
            [("PHECODE","all",175),("LTPI","all",444),("PHECODE","specific",38),("LTPI","specific",280)] and
            all(abs(c["slope"]-v)<1e-12 for c,v in zip(panels,[.9797087282946966,.8544754037883587,
                   .833466416720208,.5996488516408482])) and panels[3]["same_effect_sign"]==275 and
            "standard deviation of R-squared" in figure["interpretation"],"four source figure fits and uncertainty distinction")
    study=docs["STUDY-COMPARISON"]
    require(set(study["paired_diseases"])==set(archive["full_download_diseases"]) and
            all(v["joined"]==7362467 for v in study["paired_diseases"].values()) and
            study["total_variant_comparisons"]==36812335,"five pairs of complete public association files")
    require(all(study["paired_diseases"][c["disease"]]["significant_"+c["method"]+"_total"]==c["printed_count"]
                for c in t["verified_cells"]), "Table 19a cells independently recomputed from release")
    require(all(study[k]==619 for k in ("figure_rows","assigned_by_unique_alleles_and_exact_SE",
                                        "figure_rows_with_identical_log10p","all_fig6_signs_matching")) and
            all(study[k]==0 for k in ("ambiguous_disease_rows","unassigned_disease_rows","stroke_negative_control_exact_SE_matches"))
            and study["held_out_standardized_effect_rows"]==611 and len(study["calibration"])==8 and
            sum(v["held_out_standardization_rows"] for v in study["calibration"])==611 and
            all(within(v["max_held_out_absolute_standardized_effect_difference"],0,1e-12) for v in study["calibration"])
            and "unavailable UKB LD" in study["note"],"lead assignments, held-out signed effects and restricted inputs")

def verify_evidence(study):
    scripts=("check_build.py","check_rank.py","native_qualify.py","runtime_install.py","runtime_moments.py","runtime_qualify.py","study_assets.py",
             "study_compare.py","study_figure.py","study_pair.py","study_references.py","study_roles.py","study_table19.py")
    paths=[DOC+name+".json" for name in RECEIPTS]+[TOOLS+name for name in scripts]
    paths+=[DOC+n for n in ("PAPERS.md","README.md","NATIVE.md","ORIGINAL.md")]
    raw,ids=blobs(study,paths)
    d={name:json.loads(raw[DOC+name+".json"]) for name in RECEIPTS}
    require(all(v["status"]==("MEASURED" if name=="STUDY-FIGURE6" else "PASS") for name,v in d.items()),"qualification statuses")
    build=d["BUILD"]
    check_build(study,build)
    jar=build["jar_sha256"]
    require(jar=="af615105b785f08ad61e73f713d344f40a91881799e4ce91d74abeb4c831fcfc" and
            build["source_commit"]=="2e388c33e4bb03e57af8407b64333ee623f37971" and
            all(d[n]["jar_sha256"]==jar for n in ("NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","ORIGINAL-MOMENTS","RANK-QUALIFICATION")),
            "one tested JAR across six routes")
    check_runtime(study,d["ORIGINAL-REFERENCES"],d["ORIGINAL-INSTALLER"],raw[TOOLS+"runtime_install.py"])
    check_original(d["ORIGINAL-QUALIFICATION"])
    moments = d["ORIGINAL-MOMENTS"]
    require(moments["source_config_payload_identical"] and moments["nsample_invariant"] and
            moments["source_nsample_arguments"]==[31,47000] and moments["actual_draws_per_configuration"]==1000000 and
            moments["seed"]==147 and set(moments["configurations"])=={"0","1","X"} and
            all(within(abs(v["observed_mean"]-v["theoretical_mean"]),0,.00317) and
                within(abs(v["observed_sd"]-v["theoretical_sd"]),0,.00150) for v in moments["configurations"].values()),
            "analytic moments of binary genetic liability and original ignored sample-count option")
    native=d["NATIVE-QUALIFICATION"]
    check_native(native,d["ORIGINAL-REFERENCES"])
    rank=d["RANK-QUALIFICATION"]
    require(rank["software_version"]=="1.0" and rank["source_utility_sha256"]==RINT and len(rank["comparisons"])==24
            and sum(v["rows"] for v in rank["comparisons"].values())==rank["rows_compared"]==8054 and
            all(v["matched_sample_order"] and v["all_nonfinite_masks_match"] and within(v["max_absolute_finite_difference"],0,1e-12)
                for v in rank["comparisons"].values()),"standalone rank utility controls, ties and missingness")
    check_study(d)
    boundary=native["cases"]["repeated-eigenvalue"]["source_max_abs"]
    return dict(status="PASS", study=study, jar_sha256=jar, evidence_sha256={p:sha(v) for p,v in raw.items()},
                evidence_git_blobs=ids, paper_reported_version="1.0", validated_runtime_versions=["1.0"],
                reviewed_study_role="P147 used LTPI v1.0 to estimate genetic liability from related phenotypes, "
                                    "evaluated prediction in eMERGE and used liability in REGENIE 3.2.2 GWAS of nine UK Biobank diseases.",
                historical_ukb_scores_reproduced=False,historical_independent_loci_recomputed=False,
                native_quantitative_cases=9,native_selection_cases=8,native_covariance_boundary_max_abs=boundary,
                study_figure_rows=619,study_held_out_rows=611,study_variant_comparisons=36812335,study_verified_table19_counts=4,
                study_summary="Five publicly released disease pairs provided 36,812,335 allele-matched variant comparisons. "
                              "All 619 Figure 6 entries matched the released significance and effect direction. "
                              "Standardized effects agreed in 611 held-out rows across eight calibration groups. "
                              "The source figure reports the bootstrap standard deviation of R² alongside its slopes. "
                              "The original individual-level liability scores and UK Biobank LD needed for independent locus counts were unavailable.")
