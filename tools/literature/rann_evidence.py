"""Check immutable evidence for RANN in study P051."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/rann/"
SOURCE = "ee84f4d8c474cc8ddc1ae6aa301b6643d36c8da3"
JAR = "7605a38b852291092064d0b2f03b8b137dd5e53d7228491cc152cc2b8b10fc5a"
LIBS = {
    "2.6.2": ("6ef7d5b555ab6b051da86896aeb4d18e8174b22dbe2fc1543888d3b88d9b9772", "1796927650066968", 59833),
    "2.6.3": ("df64fe85e4ea0431bd10a33807dca1294d665aef7d5d27ed71527ab7c6ca4b65", "1796927748613082", 59999),
}
PANELS = {"human-all":132864, "human-primary":85890, "human-first-pass":80412, "mouse-healthy":2087}
NEGATIVE = {"excessive-k":2, "negative-eps":2, "different-axes":2, "bd-duplicates":2, "wrong-version":3,
            "missing-runtime":3, "radius-square-overflow":2}


def require(condition, description):
    if not condition:
        raise ValueError("RANN evidence does not establish " + description)


def raw(pin, path):
    require(re.fullmatch("[0-9a-f]{40}", pin), "immutable evidence commit")
    return subprocess.check_output(["git", "show", pin+":"+path], cwd=ROOT)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def hashed(s):
    return isinstance(s, str) and re.fullmatch("[0-9a-f]{64}", s) is not None


def accurate(x, tolerance=1e-10):
    return math.isfinite(x) and 0 <= x <= tolerance


def build(study, d):
    require(d["source_commit"] == SOURCE and d["jar_bytes"] == 255802051 and d["jar_sha256"] == JAR, "final binary")
    subprocess.run(["git","merge-base","--is-ancestor",SOURCE,study], cwd=ROOT, check=True)
    tests = {"org.jlinalg.cli.Rann"+k+"CliTest": n for k,n in (("Native",5),("Original",4),("Graph",3))}
    require(d["test_groups"] == tests and d["total_tests"] == sum(tests.values()), "focused tests")
    src = d["source_blob_sha256"]
    top = {"JLinAlgCli","RannCli","RannGraphCli","RannGraphNeighbors","RannInputs","RannNativeCli","RannOriginalCli","RannTree"}
    expected = top | {"RannGraphCliTest","RannNativeCliTest","RannOriginalCliTest","original","ANN-COPYRIGHT","LGPL-2.1"}
    require({Path(p).stem for p in src} == expected and len(src)==len(expected), "executable source and notices")
    for path, sha in src.items():
        require(digest(raw(SOURCE,path)) == sha == digest(raw(study,path)), "compiled source "+path)
    classes = d["packaged_class_sha256"]
    require(all("org/jlinalg/cli/"+cl+".class" in classes for cl in top)
            and all(hashed(x) for x in classes.values()), "packaged classes")
    require(src["src/main/resources/org/jlinalg/cli/rann/ANN-COPYRIGHT.txt"] == "a38fd75d99dc1842d3413dd49e35a42139e064a8032c1f4b18be0e6845a935ad"
            and src["src/main/resources/org/jlinalg/cli/rann/LGPL-2.1.txt"] == "dc626520dcd53a22f727af3ee42c770e56c97a64fe3adb063799d8ab032fe551", "ANN attribution")
    require(set(map(tuple,d["help_commands"])) == {("--help",),("rann","--help"),
            *(("rann",op,"--help") for op in ("nn2","nn2-original","graph"))} and d["unknown_operation_exit"]==2, "normal CLI dispatch")


def original(d, version):
    require(d["version"] == version and d["successful_cases"] == len(d["cases"]) == 24
            and sum(x["rows"] for x in d["cases"].values()) == d["ranked_slots"] == 14265, "original "+version)
    for name,c in d["cases"].items():
        require(c["indices_and_order_exact"] and c["exhaustive_geometry_verified"] and c["byte_identical"]
                and hashed(c["direct_sha256"]) and c["direct_sha256"] == c["packaged_sha256"]
                and c["max_abs_distance_error"] == 0 and accurate(c["max_abs_euclidean_reconstruction_error"]), name)
    approx = d["approximate_vs_exact_changed_indices"]
    require(set(approx) == {"random-"+t+"-"+s for t in ("kd","bd") for s in ("standard","priority","radius")}
            and all(n>0 for n in approx.values()), "six approximate searches")
    require(d["failed_or_skipped_controls"] == len(NEGATIVE)
            and {k:v["exit"] for k,v in d["failure_controls"].items()} == NEGATIVE
            and d["raw_bd_duplicate_failure"] == {"exit":1, "error":"stack overflow"}, "release-specific safeguards")


def native(d):
    cases = d["cases"]
    require(set(d["checked_versions"]) == set(LIBS) and d["case_count"] == len(cases) == 37, "native cases")
    for name,c in cases.items():
        require(c["releases_identical"] and c["original_ordered_indices_match"] and c["max_original_distance_error"] == 0
                and accurate(c["max_exhaustive_metric_error"],1e-12), name)
    for field,target in [("ranks",5700),("missing_ranks",1334),("ranks_above_exact_distance",1136)]:
        require(sum(c[field] for c in cases.values()) == target == d["total_ranks" if field=="ranks" else field], field)
    require(all(hashed(v) for v in d["input_sha256"].values()) and d["max_original_distance_error"]==0
            and accurate(d["max_exhaustive_metric_error"],1e-12), "reference distances")


def references(d):
    refs = d["ORIGINAL-REFERENCES"]["objects"]
    releases = d["ORIGINAL-INSTALLER"]["releases"]
    require({r["version"] for r in refs} == set(releases) == set(LIBS) and len(refs)==2, "two runtimes")
    for r in refs:
        v = r["version"]
        require((r["sha256"],r["generation"],r["bytes"]) == LIBS[v] and r["full_readback"]
                and r["uri"]+"#"+r["generation"] in r["restore"] and releases[v]["pin"] == r["sha256"]
                and releases[v]["probe"].startswith("PASS | "+v+" |"), "runtime restore and probe "+v)
    require({k:v["exit"] for k,v in d["ORIGINAL-INSTALLER"]["controls"].items()} == {"absent-r":3,"wrong-source":2}, "installer")
    archive = d["STUDY-REFERENCES"]
    r = archive["reference"]
    require((r["generation"],r["sha256"],r["bytes"]) == ("1796928224091495","8ec5dae7c940b81296529ac7bf8ef541bcf5be26c224e8d4f60bd4305465dc2d",2911435)
            and r["complete_generation_readback"] and r["uri"]+"#"+r["generation"] in r["restore"], "coordinate archive")
    members = {x["file"]:x for x in archive["members"]}
    require(len(members)==6 and all(hashed(x["sha256"]) and x["bytes"]>0 for x in members.values())
            and members["human-all.tsv"]["sha256"] == d["STUDY-COORDINATES"]["panels"]["human-all"]["sha256"], "reference members")


def measured(d):
    handoff = d["GRAPH-IGRAPH"]
    require(handoff["rann"]=="2.6.2" and handoff["igraph"]=="2.3.1" and
            set(handoff["verified"])=={"ordered endpoints","Euclidean weights","loop degrees","multiplicity"}, "independent igraph")
    original = {(c["self"],c["reciprocal"]):tuple(int(c[k]) for k in ("vertices","edges","loops","degree_sum"))
                for c in handoff["cases"]}
    require(original=={("drop","collapse"):(5,3,0,6),("drop","keep"):(5,6,0,12),
                       ("keep","collapse"):(5,8,5,16),("keep","keep"):(5,11,5,22)}, "four graph policies")
    source = d["STUDY-SOURCE-ROLES"]
    role = source["papers"]["P051"]["primary"]
    reported = source["reported"]
    require(source["frozen_papers"]==250 and source["direct_uses"]==1 and set(source["papers"])=={"P051"}
            and role["paragraph"]==127 and role["sha256"]=="80af4122976cea28d7fe096ac068308a6fd8e6db90608889a369b0daeb6e5527"
            and reported["version"]=="2.6.2" and reported["k"]==6 and reported["maximum_distance_inclusive"]==250
            and len(source["unresolved"])==4, "paper attribution and unresolved graph conventions")
    coords = d["STUDY-COORDINATES"]
    require({k:v["rows"] for k,v in coords["panels"].items()}==PANELS and
            all(v["rows"]==v["unique_coordinates"] and hashed(v["sha256"]) for v in coords["panels"].values())
            and coords["human"]["first_pass"]["output_cells"]==80412
            and "Clinical grouping" in coords["human"]["first_pass"]["limitation"], "measured coordinate panels")
    fig, ed = d["STUDY-PUBLISHED"]["fig5e"], d["STUDY-PUBLISHED"]["ed9e"]
    require((fig["rows"],fig["hubs"],fig["categories"],fig["reported_assignments"],ed["cell_types"]) == (50,5,10,34282,11)
            and accurate(ed["max_abs_upper_discrepancy"],2e-7) and accurate(ed["max_abs_lower_discrepancy"],2e-7), "published aggregates")
    bars = d["STUDY-FIGURE-CROSSWALK"]
    printed = bars["printed_ed9e_occurrences"]
    require(len(printed)==11 and sum(printed.values())==bars["ed9e_neighbor_occurrences"]==35162
            and printed["undetermined"]==bars["ed9e_undetermined_occurrences"]==3811
            and bars["focal_count_from_printed_totals_and_published_means"]==ed["rounded_common_effective_n"]==2931
            and 35162-3811+2931==bars["fig5e_assigned_plus_focal"]==fig["reported_assignments"]
            and bars["all_11_bar_totals_match_rounded_mean_times_n"] and bars["all_11_sd_se_ratios_support_same_rounded_n"]
            and bars["unchanged_categories"]==9 and bars["pdf_page"]==35 and hashed(bars["source_pdf_sha256"]),
            "independent public figure and table crosswalk")
    q = d["STUDY-QUALIFICATION"]
    require(q["rann_version"]=="2.6.2" and q["maximum_distance_inclusive"]==250 and q["self"]=="drop identity self"
            and q["reciprocal"]=="collapse" and q["coordinate_unit"]=="full-resolution image pixels"
            and "final clinical annotations and graph edges were not supplied" in q["scope"], "scope of reanalysis")
    require(set(q["cases"]) == {f"{p}-{k}" for p in PANELS for k in (6,7)}, "paper k and alternative self convention")
    ranks = edges = 0
    for panel,n in PANELS.items():
        for k in (6,7):
            c = q["cases"][f"{panel}-{k}"]
            nn, brute, g = c["neighbors"], c["independent_bruteforce"], c["graph"]
            require(c["passed"] and set(nn)=={"original","native"}, "both pipelines "+panel)
            for z in nn.values():
                require(z["rows"]==n*k and z["ordered_index_mismatches"]==z["out_of_tolerance_distance_entries"]==0
                        and accurate(z["max_abs_distance_from_original"]) and accurate(z["max_abs_distance_from_direct_geometry"]), panel)
            require(brute["queries"]==128 and brute["distances_evaluated"]==128*n and brute["ordered_neighbor_distances"]==128*k
                    and accurate(brute["max_abs_difference"]), "exhaustive checkpoint "+panel)
            require(g["original_vertices"]==g["self_hits"]==n and g["original_directed_ranks"]==n*k
                    and g["original_unique_undirected_edges"]==g["packaged_undirected_edges"]>0
                    and all(g[f]==0 for f in ("missing_original_edges","unexpected_edges","duplicate_output_edges","degree_mismatches"))
                    and accurate(g["max_abs_weight_difference"]), "graph vertices, edges, weights and degrees "+panel)
            ranks += n*k
            edges += g["packaged_undirected_edges"]
    require((ranks,edges)==(3916289,1909951), "combined rank and edge totals")
    mult = d["STUDY-MULTIPLICITY"]
    mean = 35162/2931
    require(mult["published_focal_count"]==2931 and mult["published_neighbor_occurrences"]==35162
            and mult["observed_mean_neighbor_occurrences_per_focal"]==mean
            and set(mult["cases"])=={f"{p}-{k}" for p in PANELS if p.startswith("human-") for k in (6,7)},
            "published occurrence sensitivity")
    for case,m in mult["cases"].items():
        panel, kth = case.rsplit("-",1)
        lower, upper = m["simple_graph"], m["multiplicity_preserving_graph"]
        require(m["raw_requested_ranks"]==int(kth) and m["self"]==("keep" if kth=="6" else "drop")
                and m["multiplicity_preserved"] and m["edge_occurrences"]==m["independently_checked_occurrences"]>0
                and m["loops"]==(PANELS[panel] if kth=="6" else 0) and accurate(m["max_weight_difference"])
                and lower["highest_possible_n_target_mean"]+1 < mean and not lower["published_mean_inside_interval"]
                and upper["lowest_possible_n_target_mean"]<=mean<=upper["highest_possible_n_target_mean"]
                and upper["published_mean_inside_interval"], "multiplicity sensitivity "+case)
    return ranks,edges


def verify_evidence(study):
    names = ["BUILD-QUALIFICATION","NATIVE-QUALIFICATION","ORIGINAL-INSTALLER","ORIGINAL-REFERENCES",
             *("ORIGINAL-"+v for v in LIBS),"STUDY-SOURCE-ROLES","STUDY-COORDINATES","STUDY-PUBLISHED",
             "STUDY-REFERENCES","STUDY-QUALIFICATION","STUDY-FIGURE-CROSSWALK","GRAPH-IGRAPH","STUDY-MULTIPLICITY"]
    payload = {DOC+n+".json":raw(study,DOC+n+".json") for n in names}
    d = {n:json.loads(payload[DOC+n+".json"]) for n in names}
    require(all(v["status"]=="PASS" for v in d.values()), "complete passing receipts")
    for name in ("BUILD-QUALIFICATION","NATIVE-QUALIFICATION","STUDY-QUALIFICATION","GRAPH-IGRAPH","STUDY-MULTIPLICITY",*("ORIGINAL-"+v for v in LIBS)):
        require(d[name]["jar_sha256"]==JAR, "same final distribution in "+name)
    build(study,d["BUILD-QUALIFICATION"])
    references(d)
    native(d["NATIVE-QUALIFICATION"])
    for version in LIBS:
        original(d["ORIGINAL-"+version],version)
    ranks,edges = measured(d)
    summary = (f"Four public coordinate panels from one human tissue section and one healthy mouse section yielded "
               f"{ranks:,} ordered neighbor ranks per implementation and {edges:,} undirected edges across eight "
               "six- and seven-rank comparisons. Native Java and the original RANN 2.6.2 adapter matched direct R "
               "on neighbor identity, distance and graph weights. P051 reports six neighbors and a 250-unit cutoff. "
               "The published figures reconcile 35,162 neighbor occurrences with 34,282 assigned occurrences "
               "after removing 3,811 undetermined labels and adding 2,931 focal neutrophils. "
               "The published mean of 11.997 neighbor occurrences exceeds the simple-graph degree bounds for the "
               "tested human panels and falls within the multigraph bounds. The final clinically annotated graph was unavailable.")
    return {"status":"PASS","study":study,"jar_sha256":JAR,"study_summary":summary,
            "evidence_sha256":{p:digest(b) for p,b in sorted(payload.items())},
            "paper_reported_version":"2.6.2","validated_runtime_versions":list(LIBS),
            "study_ranks_per_engine":ranks,"study_graph_edges":edges,"historical_clinical_graph_reproduced":False}
