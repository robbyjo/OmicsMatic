"""Check immutable execution and paper evidence for Ballgown in study P223."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/ballgown/"
SOURCE = "b1ac69d01c709aee3a1b262ea333153091943234"
JAR = "7d3a141407692ff2774afa6ace87193740431833065d66dbf9b2d56d3532dcbd"
VERSIONS = ("2.36.0", "2.46.0")
ARCHIVES = dict(zip(VERSIONS, ("3b4965a6e33830631a07df7bc8a1508b84d716844cb8afc159f546e0f0da6a74",
                              "21cea4e1c73a119584ed5cc8d3e498bc970e976f7aa7f7542cdacabbfee17bda")))
MEASURES = {"gene": ["FPKM"], "transcript": ["FPKM", "cov"], "intron": ["rcount", "ucount", "mrcount"],
            "exon": ["rcount", "ucount", "mrcount", "cov", "cov_sd", "mcov", "mcov_sd"]}
ARCHIVED_ROWS = {"gene": (1410, 830, 314), "transcript": (4564, 2924, 443)}


def require(test, field):
    if not test:
        raise ValueError("Ballgown evidence does not establish " + field)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def hashed(text):
    return isinstance(text, str) and re.fullmatch(r"[0-9a-f]{64}", text) is not None


def raw(pin, path):
    require(isinstance(pin, str) and re.fullmatch(r"[0-9a-f]{40}", pin), "full immutable commit")
    return subprocess.check_output(["git", "show", pin+":"+path], cwd=ROOT)


def modes(separator):
    return {f+separator+m for f, measures in MEASURES.items() for m in measures}


def accurate(x, tolerance):
    return math.isfinite(x) and 0 <= x <= tolerance


def build(study, b):
    require(b["source_commit"] == SOURCE and b["jar_sha256"] == JAR and b["jar_bytes"] == 255751505
            and b["compiled_classes_verified"] == 10418 and b["hosted_actions_used"] is False, "final build")
    subprocess.run(["git", "merge-base", "--is-ancestor", SOURCE, study], cwd=ROOT, check=True)
    source = b["source_blob_sha256"]
    require({Path(k).stem for k in source} == {"JLinAlgCli","BallgownCli","BallgownNativeCli","BallgownOriginalCli",
            "BallgownInputs","BallgownGenes","BallgownTables","BallgownNativeCliTest","BallgownOriginalCliTest","original"},
            "complete executable implementation")
    for path, sha in source.items():
        require(digest(raw(SOURCE,path)) == sha == digest(raw(study,path)), "tested source " + path)
    require(b["r_bridge_sha256"] == source["src/main/resources/org/jlinalg/cli/ballgown/original.R"]
            and b["total_tests"] == 10 and b["test_groups"] == {"org.jlinalg.cli.Ballgown"+k+"CliTest":5
            for k in ("Native","Original")} and b["unknown_operation_exit"] == 2, "packaged R and focused tests")
    require({tuple(x) for x in b["help_commands"]} == {("--help",), ("ballgown","--help"),
            *(("ballgown",op,"--help") for op in ("expression","expression-original","stattest-original"))},
            "normal entry points")


def metric(q, samples):
    require(q["samples"] == samples and q["rows"] > 0 and q["finite"]+q["missing"] == q["rows"]*samples
            and hashed(q["reference_sha256"]) and accurate(q["max_scaled"], 1e-12)
            and math.isfinite(q["max_abs"]) and q["max_abs"] >= 0, "complete direct R matrix")
    return q["rows"]*samples


def native(q):
    require(q["qualified_operations"] == 26 and q["original_tables"] == 52 and set(q["sources"]) == set(VERSIONS)
            and all(q["sources"][v][1] == v for v in VERSIONS), "native reference releases and matrices")
    finite = missing = 0
    for design, n in (("overlap",2), ("package",20)):
        case = q["cases"][design]
        require(set(case) == modes("."), design+" scalar modes")
        for entry in case.values():
            require(hashed(entry["matrix_sha256"]), design+" matrix SHA")
            by = entry["releases"]
            require(set(by) == set(VERSIONS) and by[VERSIONS[0]] == by[VERSIONS[1]], "cross-version R equality")
            z = by[VERSIONS[0]]
            metric(z, n)
            finite += z["finite"]
            missing += z["missing"]
    require(q["summary"] == dict(finite=finite, missing=missing) and (finite,missing) == (126758,2),
            "complete native measurements")
    require(q["independent_exon_union"] == dict(bases=44, transcript_bases=[20,20,10,10],sample_numerators=[230,250]),
            "independent exon-union and transcript-weight algebra")
    require(q["negative_controls"] == {k:dict(exit_code=v,scientific_product=False) for k,v in
            {"undefined-gene-cov":2,"missing-measure":2,"absent-table-family":3}.items()}, "unsupported/absent cases")


def generation(r):
    uri = r["uri"]+"#"+str(r["generation"])
    require(str(r["generation"]).isdecimal() and uri.startswith("gs://") and uri in str(r["restore"])
            and r["bytes"]>0 and hashed(r["sha256"]) and
            (r.get("full_readback") is True or r.get("complete_generation_readback") is True), "restorable source "+uri)


def references(d):
    inst = d["ORIGINAL-INSTALLER"]
    require(inst["source_commit"] == SOURCE and inst["script_sha256"] == digest(raw(SOURCE,"tools/literature/ballgown/runtime_install.py"))
            and inst["controls"]["unavailable-r"]["exit"] == 3 and inst["controls"]["wrong-archive"]["exit"] == 2,
            "original software installer and controls")
    archives = d["ORIGINAL-REFERENCES"]["objects"]
    require(len(archives) == 2 and {x["version"] for x in archives} == set(VERSIONS), "two authentic archives")
    for x in archives:
        generation(x)
        v = x["version"]
        runtime = inst["releases"][v]
        require(runtime["status"] == "PASS" and v in runtime["library_probe"] and runtime["sha256"] == x["sha256"] == ARCHIVES[v]
                and x["public_simulated_ctab_files"] == 100 and x["ctab_names_and_content_sha256"] ==
                "3e07e3bd04e62b0ade3225213fdfe305ba1ec94d04f75aa65988b1eec4c55b07", v+" installed and simulated fixtures")
    refs = d["STUDY-REFERENCES"]
    generation(refs["reference"])
    require(refs["reference"]["sha256"] == "cc9c32745a594cca92bba1eefc50d6e167bf36a986af457c9bdfe7dc35662e78"
            and refs["reference"]["bytes"] == 3544546, "authenticated measured sample bundle")
    members = refs["member_sources"]
    require(refs["workspace_bundle_members"] == 38 and len({m["file"] for m in members}) == len(members) == 36
            and sum(m["file"].endswith(".ctab") for m in members) == 30
            and all(m["bytes"]>0 and hashed(m["sha256"]) for m in members)
            and refs["source_archive"]["sha256"] == "b3134cf8d1165d6ec04413af6b984f96c326ae1b48f4c16bdc60b3c6889430c4",
            "six-library archive and six original results")
    idx = d["P223-INDEX"]
    generation(idx)
    s = idx["source"]
    require(idx["bytes"] == s["index_bytes"] == 4210306865 and idx["sha256"] == s["index_sha256"]
            == "1bbb761c9e1b33eda3f6daf087dec08689b1df48efc4964581f9a3d39b863188"
            and s["index_etag"] == "9401f319a25c319ef9e1fb78e7c938a0-502" and s["reference_sequence_count"] == 194
            and set(s["index_members"]) == {f"genome.{i}.ht2" for i in range(1,9)}
            and all(hashed(h) for h in s["index_members"].values()), "public GRCh38 reference and 8 index members")
    require(s["selected_contig"] == "22" and s["chromosome_annotation_features"]["transcript"] == 4910
            and s["gencode_sha256"] == "35d4f6bfb36e771825e38efeee5357617433aae60ecb978d3a4e692aaac1143f"
            and s["gencode_source"].endswith("#1796506961860080"), "GENCODE v31 chromosome-22 features")


def original(q, version):
    require(q["version"] == q["r_packages"]["ballgown"] == version and q["qualified_cases"] == 28
            and q["samples"] == 20 and q["original_ctab_files"] == 100
            and all(q[k] is True for k in ("source_ctab_bytes_preserved","samples_reversed",
                                           "phenotypes_matched_by_id","same_directory_basename")), "original sample identity")
    cases = q["cases"]
    models = {"category-fc","adjusted-gene","two-group-difference","spline","three-group","no-library-adjustment",
              "filtered-transcript","filtered-gene"}
    exits = {"empty-filter":2,"singleton":2,"absent-phenotype":2,"mismatched-release":3,"missing-library":3,
             "impossible-gene-cov":2,"geometry":2}
    require(set(cases) == modes("-") | models | set(exits), version+" actual grid")
    finite = undefined = identical = 0
    for name, c in cases.items():
        require(c["exit"] == exits.get(name,0), version+" exit "+name)
        if name in exits:
            require(bool(c["required_diagnostic"]), version+" diagnostic "+name)
            continue
        require(c["features"]>0 and c["finite_values"]>0 and c["matched_nonfinite"]>=0
                and hashed(c["source_output_sha256"]) and hashed(c["packaged_output_sha256"])
                and accurate(c["max_abs_difference"],1e-12), version+" actual direct comparator "+name)
        require(c["finite_values"]+c["matched_nonfinite"] == c["features"]*(c["columns"]-(2 if name in models else 1)),
                "all original cells "+name)
        require(c["byte_identical"] == (c["source_output_sha256"] == c["packaged_output_sha256"]), "file identity "+name)
        if name in modes("-"):
            require(c["byte_identical"] is True, "full original expression matrix "+name)
        finite += c["finite_values"]
        undefined += c["matched_nonfinite"]
        identical += c["byte_identical"]
    require((finite,undefined,identical) == (132113,4,20), version+" full result accounting")
    for kind, size in (("transcript",96),("gene",90)):
        c = cases["filtered-"+kind]
        require(c["transcripts_before_filter"] == 100 and c["transcripts_after_filter"] == 96 and c["features"] == size,
                version+" strict variance filter")
    require("difference" in cases["two-group-difference"]["required_diagnostic"] and
            "2-group" in cases["three-group"]["required_diagnostic"], "flagged original fold-change semantics")


def model(c, expected):
    require(c["reference_rows"] == c["observed_rows"] == c["shared_rows"] == expected and
            all(c[k] == 0 for k in ("reference_only","observed_only","nominal_decision_mismatches","fdr_decision_mismatches")),
            "historical IDs and association decisions")
    require(set(c["statistics"]) == {"fc","pval","qval"}, "all three original statistics")
    for s in c["statistics"].values():
        require(s["finite_pairs"] == s["within_scaled_1e10"] and s["finite_pairs"]+s["shared_nonfinite"] == expected
                and s["missing_disagreements"] == 0 and accurate(s["max_scaled_difference"],1e-10),
                "finite results, missing results and numerical precision")


def study_evidence(d):
    r = d["STUDY-SOURCE-ROLES"]
    p = r["papers"]["P223"]
    require(r["frozen_papers"] == 250 and r["direct_uses"] == 1 and set(r["papers"]) == {"P223"}
            and p["doi"] == "10.1016/j.ajhg.2024.06.018" and p["primary"]["paragraph"] == 10
            and p["primary"]["sha256"] == "4c5b5a51658efb96cabd0943ccfec2ce8e97b73de281161bc3befafcfa197df1"
            and p["primary"]["matched"] == ["Ballgown"] and r["citation_only"]["P102"]["body_matches"] == []
            and r["other_roles"]["edgeR"] == "Differential gene expression"
            and r["other_roles"]["Salmon"] == "Generates read counts", "actual method and citation-only scopes")
    hist = d["STUDY-HISTORICAL"]
    require(hist["status"] == "MEASURED" and hist["samples"] == 6 and len(hist["cases"]) == 6, "six original archived tables")
    for feat, counts in ARCHIVED_ROWS.items():
        for suffix, n in zip(("", "_filtered", "_sig"), counts):
            for v in VERSIONS:
                model(hist["cases"][f"UHR_vs_HBR_{feat}_results{suffix}.tsv"][v], n)
    q = d["STUDY-QUALIFICATION"]
    require(q["full_historical_grid"] is True and q["measured_samples"] == 6 and
            [q[k] for k in ("native_expression_cases","original_expression_cases","original_model_cases")] == [13,4,8],
            "six measured independent libraries and full control grid")
    results = q["results"]
    require(len(results)==25 and all(c["pass_case"] is True and c["exit_code"] == 0 for c in results.values()),
            "all 25 measured reference-RNA cases")
    def matrix(c):
        require(c["samples"] == 6 and c["features"]>0 and c["cells"] == c["features"]*6 and c["missing_disagreements"] == 0
                and c["ordered_ids_identical"] is True and accurate(c["max_scaled_difference"],1e-10), "six-sample matrix")
    cells = 0
    for name in modes("-"):
        z = results["native-"+name]["comparisons"]
        require(set(z) == set(VERSIONS), "measured native comparison to both R editions")
        for v in VERSIONS:
            matrix(z[v])
            require(z[v]["features"] == {"exon":12764,"intron":7620,"gene":1410,"transcript":4564}[name.split("-")[0]],
                    "observed feature count " + name)
        cells += z[VERSIONS[0]]["cells"]
    require(cells == 736476, "all measured reference-RNA cells")
    for v in VERSIONS:
        for feat, (full, filtered, nominal) in ARCHIVED_ROWS.items():
            matrix(results[f"{v}-{feat}-expr"]["comparisons"])
            for suffix,n in (("full",full),("filtered",filtered)):
                c = results[f"{v}-{feat}-{suffix}"]["comparisons"]
                model(c["against_direct"], n)
                model(c["against_archived"], n)
                if suffix == "filtered":
                    model(c["against_archived_nominal"], nominal)
    t = d["STUDY-PUBLISHED"]
    require(t["samples"] == 16 and t["compared_tpm_values"] == t["unique_matched_symbols"]*16 == 443648
            and t["no_remapping_or_imputation"] is True and t["unmodified_ensembl_ids_matching_geo"] == 0
            and t["tpm_agreement_by_absolute_tolerance"]["0"] == 262008
            and t["tpm_agreement_by_absolute_tolerance"]["0.0005"] == 441610
            and "day 21" in t["caption_discrepancy"] and "day 20" in t["caption_discrepancy"],
            "source-reported Salmon TPM, unresolved IDs and caption discrepancy")
    return cells


def reads(q, index):
    require(q["public_study"] == "GSE272900" and q["libraries"] == 16 and q["total_pairs"] == 4000000
            and q["study_differential_expression_reproduced"] is False, "actual P223 public read subset")
    inputs = q["inputs"]
    catalog = q["input_provenance"]
    recipe = catalog["reference_recipe"]
    source = index["source"]
    recipe_sha = digest(json.dumps(recipe, sort_keys=True, separators=(",", ":")).encode())
    require(recipe_sha == catalog["reference_recipe_sha256"] and recipe["schema"] == 1
            and recipe["index_sha256"] == source["index_sha256"] and recipe["index_members"] == source["index_members"]
            and recipe["gtf_sha256"] == source["chromosome_annotation_sha256"] and recipe["chromosome"] == "22"
            and recipe["paired_spots"] == 250000 and recipe["hisat2_args"] == ["--dta","--seed","0","-p","2"]
            and recipe["stringtie_args"] == ["-e","-B","-p","1"] and recipe["strand_option"] == "unstranded defaults"
            and set(recipe["binaries"]) == {"hisat2","hisat2-align-s","stringtie"}
            and all(hashed(h) for h in recipe["binaries"].values()), "exact alignment and quantification recipe and index")
    require(catalog["ordered_manifest_verified"] is True and catalog["all_regional_records_verified"] is True
            and catalog["source_pairs"] == q["total_pairs"] and catalog["primary_mates_verified"] == 2*q["total_pairs"]
            and catalog["libraries"] == len(inputs) and hashed(catalog["reference_recipe_sha256"]),
            "independently verified ordered sample manifest and all 8,000,000 primary BAM mates")
    require(len(inputs) == 16 and {x["run"] for x in inputs} == {f"SRR{i}" for i in range(29932330,29932346)}
            and [x["sample"] for x in inputs] == [f"GSM{i}" for i in range(8414381,8414397)]
            and {(x["day"],x["replicate"]) for x in inputs} == {(d,i) for d in (0,10,20,26) for i in range(1,5)},
            "public accession, day and replicate identity")
    for x in inputs:
        require(x["pairs"] == 250000 and x["selected_contig"] == "22" and x["chromosome_alignment_records"] > 0
                and set(x["outputs"]) == {"t_data.ctab","e_data.ctab","i_data.ctab","e2t.ctab","i2t.ctab"}
                and set(x["source_pairs"]) == {x["run"]+f"_{i}.fastq.gz" for i in (1,2)}
                and len(x["uncompressed_mate_sha256"]) == 2 and
                all(hashed(h) for h in [*x["outputs"].values(),*x["source_pairs"].values(),*x["uncompressed_mate_sha256"]]),
                "per-sample read pairs and ctab fingerprints")
        p = x["provenance"]
        require(p["status"] == "PASS" and p["primary_mates_verified"] == 2*x["pairs"]
                and p["forward_mates"] + p["reverse_mates"] == p["primary_mates_verified"]
                and min(p["forward_mates"], p["reverse_mates"]) >= 0
                and 0 < p["primary_mapped_records"] <= p["primary_mates_verified"]
                and p["regional_records"] == x["chromosome_alignment_records"] and hashed(p["regional_sam_sha256"])
                and p["bam_program_commands_verified"] is True and p["stringtie_header_verified"] is True
                and p["recipe_source"] in {"saved-and-verified", "verified-from-first-run-headers"}
                and p["reference_recipe_sha256"] == catalog["reference_recipe_sha256"],
                "actual primary BAM reads, regional alignments and small-study quantification recipe " + x["run"])
    require(q["alignment_records"] == sum(x["chromosome_alignment_records"] for x in inputs)
            and set(q["modes"]) == modes(".") and all(q["r_versions"][v][1] == v for v in VERSIONS),
            "total chromosome 22 alignments, original versions and all modes")
    cells = 0
    for name,z in q["modes"].items():
        require(hashed(z["matrix_sha256"]) and set(z["comparisons"]) == set(VERSIONS), name+" expression identity")
        for v in VERSIONS:
            n = metric(z["comparisons"][v], 16)
            if v == VERSIONS[0]:
                cells += n
            if name in {"gene.FPKM","transcript.FPKM"}:
                require(metric(z["original_adapter_comparisons"][v],16) == n, "original adapter "+name)
        require(0 <= z["positive_values"] <= n, name+" measured cells")
        if name in {"gene.FPKM","transcript.FPKM","exon.rcount","intron.rcount"}:
            require(z["positive_values"] > 0, "observed "+name)
    require(q["matrix_values_per_R_version"] == cells, "read-derived expression denominator")
    return cells


def verify_evidence(study):
    names = ["BUILD-QUALIFICATION","NATIVE-QUALIFICATION","ORIGINAL-INSTALLER","ORIGINAL-REFERENCES",
             *("ORIGINAL-"+v for v in VERSIONS),"STUDY-SOURCE-ROLES","STUDY-HISTORICAL","STUDY-QUALIFICATION",
             "STUDY-PUBLISHED","STUDY-REFERENCES","P223-READS","P223-INDEX"]
    paths = {n:DOC+n+".json" for n in names}
    payload = {p:raw(study,p) for p in paths.values()}
    d = {n:json.loads(payload[p]) for n,p in paths.items()}
    require(all(x["status"] == ("MEASURED" if n=="STUDY-HISTORICAL" else "PASS") for n,x in d.items()),
            "complete original evidence")
    build(study, d["BUILD-QUALIFICATION"])
    for n in ("NATIVE-QUALIFICATION","STUDY-QUALIFICATION","P223-READS",*("ORIGINAL-"+v for v in VERSIONS)):
        require(d[n]["jar_sha256"] == JAR, "consistent final JAR "+n)
    references(d)
    native(d["NATIVE-QUALIFICATION"])
    for v in VERSIONS:
        original(d["ORIGINAL-"+v], v)
    reference_cells = study_evidence(d)
    study_cells = reads(d["P223-READS"], d["P223-INDEX"])
    summary = (f"All 13 expression measurements agreed with Ballgown 2.36.0 and 2.46.0 on {study_cells:,} values "
               "from the first 250,000 read pairs in each of 16 public P223 libraries. Reads aligned to GRCh38 and "
               "quantification used chromosome 22. Six independent reference-RNA libraries reproduced six archived "
               "differential-expression tables. P223 used edgeR for differential expression.")
    return {"status":"PASS", "study":study, "jar_sha256":JAR, "evidence_sha256":{p:digest(b) for p,b in sorted(payload.items())},
            "study_summary":summary, "validated_runtime_versions":list(VERSIONS), "paper_reported_version":None,
            "study_matrix_cells":study_cells, "study_libraries":16, "study_pairs":4000000,
            "study_primary_fastq_mates_verified":d["P223-READS"]["input_provenance"]["primary_mates_verified"],
            "study_chromosome22_alignments":d["P223-READS"]["alignment_records"],
            "reference_rna_samples":6, "reference_rna_matrix_cells":reference_cells, "archived_model_tables":6,
            "published_salmon_tpm_comparisons":443648, "study_differential_expression_reproduced":False}
