"""Check immutable evidence before giving MendelVar a scoped family credit."""
import hashlib
import json
import re
import subprocess
from pathlib import Path

from dragen_catalog import raw_git
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/mendelvar/"
SCRIPTS = "tools/literature/mendelvar/"
RESOURCE = "src/main/resources/org/jlinalg/mendelvar/"
UPSTREAM = "1edd23fe19ccf53cdb1568bf47162db24aa1ccac3d1fe745b26f2d97afb78772"
WORKBOOK = "4a7f5045747e35b26b223ad3dc6de93d0453967ce109409948ee5200549e5008"


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}",commit or "") is not None, "Supply the full scientific commit")
    paths = subprocess.check_output(["git","ls-tree","-r","--name-only",commit,"--",DOC,SCRIPTS,RESOURCE,
        "src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli"],cwd=ROOT,text=True,encoding="utf8").splitlines()
    hashes = {}
    for path in paths:
        name = path.rsplit("/",1)[-1]
        if "CLEANUP" in name or name in {"CATALOG-SCOPE.json","REGISTRY.json","check_catalog.cjs"}:
            continue
        if path.startswith((DOC,SCRIPTS,RESOURCE)) or name.startswith("MendelVar") or name=="JLinAlgCli.java":
            hashes[path] = hashlib.sha256(raw_git(commit,path)).hexdigest()

    def read(name):
        return json.loads(raw_git(commit,DOC+name+".json"))

    source = read("ARTICLE-SOURCE")
    require(source["frozen_xml_sha256"] == source["current_xml_sha256"] and source["doi"] == "10.1038/s41588-025-02410-z" and
            source["method"]["terms"] == ["thyroid","immune","immuno"] and source["method"]["one_based_paragraph_index"] == 28,
            "Reported MendelVar role differs")
    package = read("PACKAGED-VALIDATION")
    jar = package["jar_sha256"]
    require(package["status"] == "PASS" and set(package["help"]) == {"overlap","review","study","original-overlap"} and
            package["positive_overlap_rows"] == 1 and {"missing_intervals":3,"mismatched_build":2} ==
            {key:r["exit_code"] for key,r in package["warning_cases"].items()}, "Missing packaged command or error case")
    require(len(package["tests"]) >= 2 and all(t["tests"] and not any(t[k] for k in ("failures","errors","skipped"))
            for t in package["tests"].values()), "Missing clean native or study tests")
    require(hashes[RESOURCE+"find_gene_overlaps.py"] == UPSTREAM and len(package["packaged_resources"]) >= 3 and
            all(hashes["src/main/resources/"+p] == h for p,h in package["packaged_resources"].items()),
            "Original program, attribution or packaged resource differs")

    ontologies = read("ONTOLOGY-REFERENCES")
    require(ontologies["status"] == "PASS" and {o["name"]:o["release"] for o in ontologies["objects"]} ==
            {"hp.obo":"v2025-10-22","doid.obo":"v2025-10-31"} and
            all(o["full_generation_readback"] and o["restore"][3] == o["gcs_uri"]+"#"+o["generation"]
                for o in ontologies["objects"]), "Missing complete verified ontology release")
    public = read("PUBLIC-RELEASE-CHECK")
    require(public["status"] == "PASS" and public["input_workbook_sha256"] == WORKBOOK and
            public["accession"] == "GCST90572791" and public["release_excludes_23andMe"] and
            public["submitted_release_build"] == public["study_table17_build"] == "GRCh37" and
            public["study_table7_build"] == "GRCh38" and public["study_leads"] == public["matched_release_rows"] == 350 and
            public["rsIDs_with_multiple_release_rows"] == 0 and public["release_rows_scanned"] == 34556406 and
            public["same_build_coordinate_lookup_loci"] == 202 and len(public["coordinate_discrepancies"]) == 7,
            "Public summary-statistic cohort or build comparison differs")
    counts = public["comparison_counts"]
    require(counts["same_GRCh37"] == 195 and counts["different_GRCh37"] == 7 and counts["table17_unreported"] == 148 and
            counts["alleles_same"] == 188 and counts["alleles_reversed"] == 162, "Public release alignment counts differ")
    sources = read("STUDY-REFERENCES")["references"] + read("PUBLIC-GWAS-REFERENCE")["references"]
    require(len(sources) == 4 and all(row["readback"] and row["generation"] and row["gcs_crc32c"] for row in sources) and
            WORKBOOK in {row["sha256"] for row in sources} and public["release_sha256"] in {row["sha256"] for row in sources},
            "A paper or public summary-statistic source lacks recoverable cloud verification")
    check_measurements(read, jar, hashes)
    detail = ("Native Java intersects build-matched loci and gene intervals, searches disease text and versioned ontology terms, "
              "and reads the P120 GWAS workbook. The adapter runs the original MendelVar overlap stage. "
              "Its reconstructed Bristol dataset retains differences from the public archived overlap table. "
              "A complete rerun of the P120 historical disease database remains unavailable.")
    summary = ("The hypothyroidism workbook has 350 lead variants. Its combined-evidence worksheet flags 107 Mendelian genes "
               "across 84 loci. The paper reports 278 Mendelian genes across 168 loci before the combined-evidence selection. "
               "All 350 lead rsIDs were found in the public GWAS release excluding 23andMe. Seven of the 202 comparable "
               "GRCh37 positions differ from the published gene table.")
    return dict(scientific_commit=commit, jar_sha256=jar, qualified_scope=detail, summary=summary, files_sha256=hashes,
                native_commands=["mendelvar overlap","mendelvar review","mendelvar study"],
                upstream_commands=["mendelvar original-overlap"], historical_full_reference_replay=False)


def check_measurements(read, jar, hashes):
    study = read("STUDY-VALIDATION")
    require(study["status"] == "PASS" and study["jar_sha256"] == jar and study["workbook_sha256"] == WORKBOOK and
            study["source_leads_checked"] == study["locus_rollups_checked"] == 350 and study["evidence_rows_checked"] == 256 and
            study["table17_loci"] == 202 and study["flagged_rows_checked"] == 107 and study["mendelian_flagged_loci"] == 84 and
            study["reported_score_disagreements"] == 0 and study["article_mendelian_loci"] == 168 and
            study["article_all_mendelian_genes"] == 278 and study["article_multi_method_genes"] == 259 and
            study["article_multi_method_loci"] == 205, "Workbooks, evidence flags or published denominators differ")
    comparison = study["comparison"]
    require(comparison["reference_rows"] == 981 and comparison["reference_unique_pairs"] == 381 and
            comparison["counts"] == {"both":18,"published_only":89,"comparison_only":363}, "Cross-reference pair selection changed")
    native = read("NATIVE-VALIDATION")
    require(native["status"] == "PASS" and native["jar_sha256"] == jar, "Native report uses a different packaged JAR")
    review, geometry, ontology = (native["independent_keyword_review"],native["public_projection"],native["ontology_keyword_review"])
    require(review["input_rows"] == ontology["all_input_rows"] == 3187 and
            review["terms"] == ["thyroid","immune","immuno"] and geometry["input_loci"] == 617 and
            geometry["projected_gene_count"] == 858 and geometry["native_rows"] == geometry["independent_geometric_rows"] == 3139 and
            geometry["identical_to_exhaustive_intersections"] and geometry["published_only_rows"] == 56 and geometry["native_only_rows"] == 8,
            "Native keyword selection or interval geometry differs")
    require(study["verifier_sha256"] == hashes[SCRIPTS+"verify_p120_study.py"], "Workbook comparison code does not match the retained receipt")
    check_original_runtime(read, jar)

    require((study["source_lead_cells_checked"], study["source_evidence_cells_checked"]) == (5600, 3072)
            and study["baseline_matches_all_common_output_tables"], "Incomplete workbook field comparison")
    require(native["original_replay"]["complete_parsed_table_and_row_order_identical"]
            and (native["original_replay"]["rows"], native["original_replay"]["columns"]) == (3139, 20),
            "Native and upstream Bristol results differ")
    thyroid = native["P120_public_projection_review"]
    require((thyroid["source_loci"], thyroid["input_rows"], thyroid["overlap_loci"], thyroid["overlap_genes"]) ==
            (350, 981, 129, 360), "P120 public reference cohort differs")
    reference_digests = {obj["name"]: obj["sha256"] for obj in read("ONTOLOGY-REFERENCES")["objects"]}
    for cohort, literal, resolved, added, hits in (
            (native, (177,111,91), (378,199,207), 201, 1162),
            (thyroid, (74,37,48), (133,60,92), 59, 495)):
        direct = cohort["independent_keyword_review"]
        ontology = cohort["ontology_keyword_review"]
        fields = ("selected_rows", "selected_loci", "selected_genes")
        require(tuple(direct[k] for k in fields) == literal and tuple(ontology[k] for k in fields) == resolved
                and ontology["additional_rows_selected_only_through_ontology"] == added
                and ontology["matched_properties"] == hits and ontology["unresolved_occurrences"] == 0
                and ontology["sources"]["hpo"]["sha256"] == reference_digests["hp.obo"]
                and ontology["sources"]["do"]["sha256"] == reference_digests["doid.obo"],
                "Searches of disease descriptions or versioned ontology terms changed")
    keywords = read("STUDY-KEYWORD-COMPARISONS")
    archive = read("STUDY-RESULTS-ARCHIVE")
    require(keywords["status"] == archive["status"] == "PASS" and keywords["jar_sha256"] == jar
            and keywords["workbook_sha256"] == WORKBOOK and archive["public_release_leads"] == 350
            and archive["gene_pairs"] == 470, "Missing P120 study comparison or archived measurements")
    for label, rows, pairs, total, digest in (
            ("literal",74,49,140,thyroid["independent_keyword_review"]["selected_sha256"]),
            ("ontology_assisted",133,95,186,thyroid["ontology_keyword_review"]["output_sha256"]["selected.tsv"])):
        case = keywords["cases"][label]
        observed = case["comparison"]
        require(case["all_workbook_rows_and_rollups_matched"] and case["source_sha256"] == digest
                and observed["reference_rows"] == rows and observed["reference_unique_pairs"] == pairs
                and observed["counts"] == {"both":16, "published_only":91, "comparison_only":pairs-16}
                and observed["comparisons"] == archive["keyword_comparison_pairs"][label] == total
                and archive["member_sha256"][f"published-vs-{label}-gene-pairs.tsv"] == case["result_tsv_sha256"],
                "Published and independently selected Mendelian gene comparison differs")


def check_original_runtime(read, jar):
    upstream = read("UPSTREAM-VALIDATION")
    require(upstream["packaged_sha256"] == jar and upstream["checksums"]["find_gene_overlaps.py"] == UPSTREAM
            and upstream["original_mendelvar"]["revision"] == "3b06b9f957d319f6cf4cfdc8de13a505951e0de2"
            and upstream["restored_paths_with_spaces"] and upstream["existing_result_preserved"],
            "Original executable or packaged adapter qualification differs")
    results = upstream["comparison"]
    for case, rows in (("yap",3139), ("thyroid",981), ("boundary",14)):
        require(results[case]["direct_adapter_ordered_table_equal"] and results[case]["disease_rows"] == rows,
                "Direct original and packaged output differ for " + case)
    original = results["yap"]["archive_comparison"]
    require(not original["archived_row_multiset_equal"] and original["archive_only_rows"] == 56
            and original["original_only_rows"] == 8 and original["archive_only_disjoint_distance_range_bp"] == [277,9899],
            "Original archive discrepancy changed")
    require(upstream["original_unmodified_failure_exit_codes"] == {"no_genome_overlaps":1, "no_disease_overlaps":1}
            and {k:v["reported_exit"] for k,v in upstream["status_probes"].items()} == {
                "yap":0, "thyroid":0, "boundary":0, "no-gene":2, "no-disease":2, "missing-intervals":3,
                "missing-grch37-reference":3, "missing-pandas":3, "missing-giggle":3, "bad-bounds":2, "existing":2},
            "Original failures or missing-runtime warnings changed")
