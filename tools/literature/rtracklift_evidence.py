"""Admission evidence for the P201 liftOver workflow and its rtracklayer range engine."""
import csv
import io
import json
import subprocess
from pathlib import Path

from scdist_evidence import blobs, sha, valid_sha

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/rtracklayer-liftover/"
TOOLS = "tools/literature/rtracklayer_liftover/"
CODE = "e0785d5112dcc2cca2213663c2e5b16b6d3025d9"
FINAL_CODE = "ca3bfc2c1c13e2b87828fd7c55b9e43b14a681b5"
JAR = "65b4eb8cfc544b4acb162b273ff24650d749bebf79e74d238e5e5156cc6e60c2"
FINAL_JAR = "3845a44feebcf7568cbfdf5d60caba842c2cb14797e9e541117b18d3b4c98106"
EDITIONS = ("1.62.0", "1.72.0")
CHAIN = "5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d"
GENCODE = "9909e8123a40eca090c3f8e501633f7cc65cd6c4adb83b95009745eca3564d70"
WORKFLOW = "c62150ea41127dbbe93df2b6ab0da9aad388198563ae523a1b048dcaeab3d4dd"
ENGINE_SHA = {
    "1.62.0": "c28217936c81248f2576af8327356324ccf7101b04f3358d049f0a839dd8b0cb",
    "1.72.0": "dd885d8a0fe7fe0805ca73abf5f6523554f59108a578ed3c1db21efa2f5348df",
}
NATIVE_COUNTS = {
    "gencode-all-genes": (57820, 82410, 80, 2065),
    "gencode-chr22-exons": (27134, 27196, 76, 82),
    "few": (2, 7, 0, 2), "equal": (3, 9, 0, 3), "dense": (990, 438, 813, 177),
    "all-contigs": (990, 663, 678, 177), "literal-filter": (990, 477, 678, 159),
    "empty": (0, 0, 0, 0), "unchained": (1, 0, 1, 0),
}
DOCS = (
    "BUILD", "NATIVE-QUALIFICATION", "NATIVE-REFERENCES", "ORIGINAL-QUALIFICATION",
    "ORIGINAL-INSTALLER", "ORIGINAL-REFERENCES", "WORKFLOW-QUALIFICATION", "WORKFLOW-ENVIRONMENT",
    "STUDY-SOURCE-ROLES", "STUDY-PUBLICATION", "STUDY-DATA", "STUDY-QUALIFICATION",
    "STUDY-TSS", "STUDY-REFERENCES",
)
DRIVERS = (
    "catalog_compare.py", "catalog_reference.R", "native_qualify.py", "native_reference.R",
    "runtime_install.py", "runtime_qualify.py", "runtime_reference.R", "study_compare.py",
    "study_original.R", "study_prepare.py", "study_publication.py", "study_references.py",
    "study_roles.py", "study_run.py", "study_tss.py",
)


def require(condition, label):
    if not condition:
        raise ValueError("Incomplete liftOver evidence: " + label)


def readbacks(records, flag):
    require(records, "empty reference list")
    seen = set()
    for record in records:
        location = record["uri"] + "#" + str(record["generation"])
        restore = record["restore"]
        require(str(record["generation"]).isdecimal() and int(record["bytes"]) > 0 and
                record["uri"].startswith("gs://") and valid_sha(record["sha256"]) and
                record[flag] is True and location in restore and location not in seen, location)
        seen.add(location)


def check_build(study, build):
    require((build["status"], build["source_commit"], build["jar_sha256"], build["jar_bytes"]) ==
            ("PASS", CODE, JAR, 256054428), "compiled distribution")
    subprocess.run(["git", "merge-base", "--is-ancestor", CODE, study], cwd=ROOT, check=True)
    tests = {"org.jlinalg.cli." + k + "Test": n for k, n in {
        "RtracklayerCli": 3, "RTrackLiftCatalogCli": 3, "RTrackLiftNativeCli": 5,
        "RTrackLiftOriginalCli": 4}.items()}
    require(build["test_groups"] == tests and build["total_tests"] == 15 and
            build["unknown_operation_exit"] == 2, "tests and failure status")
    commands = {"ranges", "ranges-original", "catalog-original"}
    helps = {("--help",), ("liftover-r", "--help")} | {("liftover-r", c, "--help") for c in commands}
    require(set(map(tuple, build["help_commands"])) == helps, "three installed commands")
    classes = build["packaged_class_sha256"]
    sources = build["source_blob_sha256"]
    for name in ("JLinAlgCli", "RTrackLiftCatalogCli", "RTrackLiftChain", "RTrackLiftCli",
                 "RTrackLiftNativeCli", "RTrackLiftOriginalCli", "RtracklayerCli"):
        require("org/jlinalg/cli/" + name + ".class" in classes and
                "src/main/java/org/jlinalg/cli/" + name + ".java" in sources, name)
    require(all(valid_sha(x) for x in classes.values()) and all(
        "src/main/resources/org/jlinalg/cli/liftover-r/" + n + ".R" in sources
        for n in ("catalog", "original")), "R bridges and class hashes")
    compiled, _ = blobs(CODE, sources)
    require({p: sha(v) for p, v in compiled.items()} == sources, "build source files")
    return sources


def check_engines(d, raw):
    native = d["NATIVE-QUALIFICATION"]
    require(native["original_runtimes"] == {
        "1.62.0": ["1.62.0","2.36.0","1.54.1","R version 4.3.3 (2024-02-29)"],
        "1.72.0": ["1.72.0","2.46.0","1.64.0","R version 4.6.2 (2026-10-29)"]} and
        native["gencode_release"] == 19 and native["gencode_gtf_sha256"] == GENCODE and
        native["ucsc_hg19_to_hg38_chain_sha256"] == CHAIN, "native reference inputs and runtime")
    cases = native["cases"]
    require(set(cases) == set(NATIVE_COUNTS), "native cases")
    keys = ("input_ranges","mapped_block_ranges","zero_hit_inputs","multiple_hit_inputs")
    for name, expected in NATIVE_COUNTS.items():
        case = cases[name]
        require(tuple(case[k] for k in keys) == expected and
                case["mapped_inputs"] + case["zero_hit_inputs"] == case["input_ranges"] and
                case["exact_order_strand_coordinates_ids_and_metadata"] and
                set(case["table_sha256"]) == {"ranges.tsv","counts.tsv"} and
                all(valid_sha(s) for s in case["table_sha256"].values()), "native " + name)
    require([cases[n]["width_zero_pieces"] for n in ("dense","all-contigs","literal-filter")] ==
            [123,189,132], "mapped zero-width ranges across masks")
    nr = d["NATIVE-REFERENCES"]["objects"]
    readbacks(nr, "complete_generation_readback")
    require({(r["sha256"],r["bytes"]) for r in nr} == {(CHAIN,227698),(GENCODE,37991892)},
            "immutable human chain and GENCODE annotation")
    ref = d["ORIGINAL-REFERENCES"]
    readbacks(ref["gcs"], "full_readback")
    hashes = {r["file"]: r["sha256"] for r in ref["gcs"]}
    require(len(hashes) == 5 and hashes["liftOver_1.26.0.tar.gz"] == WORKFLOW and
            ref["workflow"]["version"] == "1.26.0" and ref["workflow"]["bioconductor"] == "3.18" and
            ref["workflow"]["git_commit"] == "9f987c73a66c70c81185c9db1d12dd7dd54d1aed" and
            set(e["version"] for e in ref["engines"]) == set(EDITIONS), "Bioconductor sources")
    inst = d["ORIGINAL-INSTALLER"]
    installed, _ = blobs(inst["source_revision"], [TOOLS+"runtime_install.py"])
    require(inst["source_revision"] == "20a5acba9e4a3a67a89b9973c240cf9990d6a372" and
            inst["installer_sha256"] == sha(installed[TOOLS+"runtime_install.py"]) and
            set(inst["canonical_runs"]) == set(EDITIONS), "installer identity")
    online = inst["online_source_install"]
    source, _ = blobs(online["source_revision"], [TOOLS+"runtime_install.py"])
    require(online["status"] == "PASS" and online["source_revision"] == "d5f40685eb62a3d6ef24c28eff145ebcd1d14551" and
            online["installer_sha256"] == "b1460d58f65ff4cdfd35471ada1a2512886b0c6e406e2e3cdf818adde7b31818" and
            online["installer_sha256"] == sha(source[TOOLS+"runtime_install.py"]) ==
            sha(raw[TOOLS+"runtime_install.py"]) and set(online["canonical_runs"]) == set(EDITIONS),
            "published direct-download installer revision")
    for edition, run in online["canonical_runs"].items():
        matched = d["ORIGINAL-QUALIFICATION"]["editions"][edition]["human-gff3-hg19-hg38"]
        require(run["status"] == "PASS" and run["input_mode"] == "download" and run["new_process_proved_private_namespace"] and
                run["replayed_human_features"] == 31 and run["smoke_outputs_sha256"] ==
                {"ranges.tsv":matched["ranges_sha256"],"counts.tsv":matched["counts_sha256"]} and
                run["loaded_versions"]["rtracklayer"] == edition and
                any(r["sha256"] == ENGINE_SHA[edition] for r in run["downloads"]) and all(
                    r["requested_url"].startswith("https://") and r["resolved_url"].startswith("https://") and
                    valid_sha(r["sha256"]) for r in run["downloads"]), "fresh official download "+edition)
    oq = d["ORIGINAL-QUALIFICATION"]
    require(oq["reference_script_sha256"] == sha(raw[TOOLS+"runtime_reference.R"]) and
            oq["qualifier_sha256"] == sha(raw[TOOLS+"runtime_qualify.py"]) and
            oq["human_fixture"]["chain_sha256"] == CHAIN and
            oq["human_fixture"]["sha256"] == ref["human_fixture"]["sha256"], "original oracles")
    expected = {
        "edge-default": (13,12,5,3), "edge-all-gzip": (13,14,3,3), "literal-period": (13,13,4,3),
        "query-heavy-order": (91,98,21,21), "header-only": (0,0,0,0), "all-unmapped": (1,0,1,0),
        "zero-width": (2,2,1,1), "human-gff3-hg19-hg38": (31,31,0,0),
    }
    require(set(oq["editions"]) == set(EDITIONS), "qualified original editions")
    for edition in EDITIONS:
        build = inst["canonical_runs"][edition]
        require(build["new_process_proved_private_namespace"] and build["status"] == "PASS" and
                build["sha256"] == hashes[build["source"]] == ENGINE_SHA[edition] and
                build["loaded_versions"]["rtracklayer"] == edition and valid_sha(build["compiled_shared_object_sha256"]),
                "original compiled namespace " + edition)
        cases = oq["editions"][edition]
        require(set(cases) == set(expected) and all(v["both_tables_byte_identical"] and
                valid_sha(v["ranges_sha256"]) and valid_sha(v["counts_sha256"]) and
                tuple(v[k] for k in ("input_rows","mapped_blocks","zero_hit_rows","multi_hit_rows")) == expected[name]
                for name,v in cases.items()), "direct/package " + edition)
    require(oq["editions"][EDITIONS[0]] == oq["editions"][EDITIONS[1]], "original release equivalence")
    errors = {"missing-r":3, "wrong-engine":3, "invalid-coordinate":2, "reserved-header":2,
              "chain-final-separator":2}
    require({k:v["exit_code"] for k,v in oq["negative"].items() if v["withheld_result_tables"]} == errors and
            oq["genuine_original_incomplete_block"] is True, "failures and raw separator requirement")


def check_publication(d):
    roles = d["STUDY-SOURCE-ROLES"]
    require((roles["frozen_papers"],roles["screened_mention_papers"],roles["direct_workflow_uses"]) ==
            (250,34,1) and roles["named_R_workflow_papers"] == ["P201"] and
            roles["other_explicit_rtracklayer_coordinate_papers"] == ["P094"], "workflow attribution")
    for paper, checksum in {"P201":"e9fbe85a71da9f6b4e608bbf694d921fbb71fa1c282c794e81a28f80b435a4bc",
                            "P094":"8d8039d76f85ce3a753874fa3ddad5534ac0dcad00f3e609d59aef0dcd83cc74"}.items():
        require(roles["papers"][paper]["primary"]["sha256"] == checksum, paper+" primary passage")
    pub = d["STUDY-PUBLICATION"]
    script = pub["sharing_script"]
    require(pub["source_commit"] == "035c9cf8c55bca4aa09152ff713eb2a54125b7df" and
            pub["scanned_files"] == len(pub["source_files"]) == 26 and all(valid_sha(r["sha256"]) and
            not r["conversion_token_lines"] for r in pub["source_files"]) and script["sha256"] ==
            "5b54f5c4420e5e3e3e34b03aa7a2bd86e18584e5ad42e2a62e4b7ebc748fb221" and
            "gene_rsID" in script["beta"] and script["BLUEPRINT_file_at_entry"] ==
            "blueprint_wp10_qtl_query_result_subset.tsv", "P201 sharing script and input boundary")
    fig = pub["figure_2"]
    require(sum(fig["counts_transcribed_from_B"].values()) == fig["disjoint_total"] == 4550 and
            fig["cohort_totals"] == {"Indonesia":1977,"GTEx":2446,"BLUEPRINT":1790} and
            "312" in fig["D"], "published Figure 2")



def check_workflow(d, raw):
    result = d["WORKFLOW-QUALIFICATION"]
    frozen = d["ORIGINAL-REFERENCES"]["workflow"]["vignette_members"]
    require(result["workflow_version"] == "1.26.0" and result["source_tarball_sha256"] == WORKFLOW and
            result["snapshot_sha256"] == frozen["liftOver/data/cur.rda"] and
            result["chain_sha256"] == frozen["liftOver/inst/extdata/hg38ToHg19.over.chain"] and
            result["comparison_script_sha256"] == sha(raw[TOOLS+"catalog_reference.R"]) and
            result["original_vignette_script_sha256"] ==
            "f94c3b08a6d0ffaa9a79afc97efd26505f635d03c4990d636f6424cba7ef5713",
            "distributed workflow and reverse chain")
    require((result["published_input_rows"],result["published_output_rows"],
             result["distinct_lost_identifiers"],result["retained_metadata_columns"]) ==
            (65795,65757,32,37) and all(result[key] is True for key in (
                "published_lost_identifier_order_verified", "source_S4_and_metadata_identical",
                "all_source_and_native_coordinates_and_strands_identical", "repeated_custom_rows_and_unmapped_verified"))
            and result["wrong_assembly_exit"] == 2 and all(valid_sha(v) for v in result["results_sha256"].values()),
            "complete hg38 to hg19 GWAS Catalog vignette")
    require(result["original_workflow_summary"] == {
                "input_rows":"65795","output_rows":"65757","unmapped_rows":"38","multi_hit_rows":"0",
                "lost_distinct_identifiers":"32","metadata_columns":"37"} and
            {r["package"]:r["version"] for r in result["runtime_versions"]} ==
            {"R":"4.3.3","liftOver":"1.26.0","gwascat":"2.34.0","rtracklayer":"1.62.0"},
            "vignette source object and original software versions")
    env = d["WORKFLOW-ENVIRONMENT"]
    versions = env["r_versions"]
    require(env["status"] == "PASS" and env["platform"] == "linux-64" and
            versions == {"liftOver":"1.26.0","gwascat":"2.34.0","rtracklayer":"1.62.0",
                         "GenomicRanges":"1.54.1","GenomeInfoDb":"1.38.1","Homo.sapiens":"1.3.1"},
            "workflow environment")
    lock = raw[DOC+"workflow-linux64.lock"]
    lines = lock.decode("utf-8").splitlines()
    require(sha(lock) == env["lock_sha256"] == "8d090fd8d75dc3cddd3ea1a564058fb1b9839d01c3ccbdde7faf17fb602f5bc6"
            and env["explicit_lock_md5_per_archive"] and
            lines[0] == "@EXPLICIT" and len(lines)-1 == env["explicit_conda_packages"] == 244 and
            len(set(lines)) == len(lines) and all(line.startswith("https://conda.anaconda.org/") and
            len(line.rsplit("#",1)[-1]) == 32 and all(c in "0123456789abcdef" for c in line.rsplit("#",1)[-1])
            for line in lines[1:]), "immutable binary lock")
    readbacks(env["reference_packages"], "complete_readback")
    require(valid_sha(env["registry_sha256"]) and len(env["reference_packages"]) == 5 and
            sum(r["bytes"] for r in env["reference_packages"]) == 157891556 and
            all(r["source_kind"] == "original_annotation_source" and r["source_md5"] == r["registry_md5"]
                and len(r["source_md5"]) == 32 for r in env["reference_packages"]), "historical annotation sources")


def check_successor(study, initial, final):
    """Bind the two tested JARs when only the GWAS workflow R resource changed."""
    require(final["status"] == "PASS" and final["jar_sha256"] == FINAL_JAR and
            final["source_commit"] == FINAL_CODE and
            final["prior_source_commit"] == CODE and final["prior_jar_sha256"] == JAR and
            final["jar_bytes"] == 256054606 and final["explicit_environment_install_dry_run_packages"] == 244 and
            valid_sha(final["linux_distribution_receipt_sha256"]), "successor distribution")
    commit = final["source_commit"]
    original = initial["source_blob_sha256"]
    compiled, _ = blobs(commit, list(original)+[TOOLS+"catalog_compare.py"])
    for older, newer in ((CODE,commit),(commit,study)):
        subprocess.run(["git","merge-base","--is-ancestor",older,newer],cwd=ROOT,check=True)
    require(final["test_groups"] == initial["test_groups"] and final["total_tests"] == 15,
            "all fifteen successor package tests")
    changed = "src/main/resources/org/jlinalg/cli/liftover-r/catalog.R"
    require(set(original) <= set(compiled) and sha(compiled[changed]) != original[changed] and
            all(sha(compiled[p]) == h for p,h in original.items() if p.startswith("src/") and p != changed),
            "unchanged Java, original range worker and tests")
    member = changed.removeprefix("src/main/resources/")
    archive = final["archive_comparison"]
    changes = archive["changed"]
    require(not archive["added"] and not archive["removed"] and
            set(changes) == {member} and
            changes[member] == {"before":original[changed],"after":sha(compiled[changed])} and
            all(valid_sha(v["before"]) and valid_sha(v["after"]) and v["before"] != v["after"]
                for v in changes.values()) and
            archive["members"] == archive["identical_entries"] + len(changes) == 29716,
            "entry-by-entry equivalence of both JARs outside the declared changes")
    smoke = final["range_smoke"]
    require(set(smoke) == {"ranges","ranges-original"} and all(
            v["input_rows"] == 9 and v["output_rows"] == 8 and v["matches_reference"] is True and
            valid_sha(v["ranges_sha256"]) and valid_sha(v["counts_sha256"]) for v in smoke.values()),
            "installed successor range commands against independent reference")
    require(smoke["ranges"] == smoke["ranges-original"], "native and original smoke tables")
    return compiled


def check_study(d, raw):
    data = d["STUDY-DATA"]
    study = d["STUDY-QUALIFICATION"]
    require(study["rtracklayer_versions"] == list(EDITIONS) and study["paper_workflow_version"] == "1.26.0",
            "study runtime versions")
    registry = d["STUDY-REFERENCES"]
    readbacks(registry["objects"], "full_generation_readback")
    refs = {r["path"]:r for r in registry["objects"]}
    cells = {"mono","neut","tcel"}
    require(set(data["source_cells"]) == cells and
            all("raw/"+c+"_psi_peer_10_all_summary.txt.gz" in refs for c in cells) and
            refs["hg19ToHg38.over.chain.gz"]["sha256"] == CHAIN and
            refs["mashR_sharing.R"]["sha256"] == d["STUDY-PUBLICATION"]["sharing_script"]["sha256"] and
            set(x["table"] for x in registry["figshare_members"]) == {"S4","S5"},
            "three BLUEPRINT association summaries and published target tables")
    p = data["P201"]
    require((p["S4"]["rows"],p["S5"]["rows"]) == (234137,3054649) and
            (p["S7"]["unique_GRCh38_positions"],p["S7"]["strict_R2_above_0_7"],
             p["S7"]["unique_variant_gene_pairs_above_0_7"],p["S7"]["distinct_target_labels_above_0_7"]) ==
            (3516,9,11,10), "P201 supplementary rows and target genes")
    permutation = d["STUDY-PERMUTATION-CHECK"]
    require(permutation["published_results"] == {"cis_sQTLs":6077,"distinct_SNPs":3658} and
            len(permutation["checks"]) == 8, "published and recomputed S4 thresholds")
    for label, count, ids in (("as_stored",6683,3949),("BH",3519,2034)):
        result = permutation["checks"]["adj_beta_pval/window_first/"+label]
        require((result["rows"],result["distinct_var_ids"]) == (count,ids), "S4 sensitivity "+label)
    palette = d["STUDY-FIGURE-SHARING"]
    require(palette["source_sha256"] == d["STUDY-PUBLICATION"]["figure_2"]["source_pdf_sha256"] and
            palette["panel"] == "Figure 2C" and palette["page"] == 8 and
            {tuple(r["cohorts"]):r["approximate_display_value"] for r in palette["pairs"]} ==
            {("BLUEPRINT","GTEx"):0.91,("BLUEPRINT","Indonesia"):0.73,("GTEx","Indonesia"):0.70},
            "digitized display estimates from the published heat map")
    variants = {"points": data["unique_points"], "allele-spans": data["unambiguous_non_SNV_ref_spans"]}
    require(variants == {"points":793025,"allele-spans":786} and set(study["cases"]) == set(variants) and
            sum(v["all_association_rows"] for v in data["source_cells"].values()) == 110673717 and
            sum(v["selected_association_rows"] for v in data["source_cells"].values()) == 28710031,
            "human coordinate panels and completeness of the three association summaries")
    routes = {"direct162","direct172","packaged162","packaged172","native"}
    for name, count in variants.items():
        case = study["cases"][name]
        hist = case["inputs_by_number_of_mapping_blocks"]
        require(case["inputs"] == count == sum(hist.values()) and count > 0 and
                case["hits"] == sum(int(k)*n for k,n in hist.items()) == sum(case["strand_of_hits"].values()) and
                case["all_ordered_fields_and_all_zero_hit_inputs_exact"] and
                set(case["output_sha256"]) == {"ranges.tsv","counts.tsv"}, "ordered "+name)
        for fields in case["output_sha256"].values():
            require(set(fields) == routes and len(set(fields.values())) == 1 and
                    all(valid_sha(v) for v in fields.values()), "direct and packaged outputs "+name)
    keys = ("exact_target_position","discordant_target_position","unmapped","multiple_chain_hits",
            "ambiguous_source_or_target_position")
    cross = study["coordinate_crosscheck"]
    require(set(cross) == {"S4","S5","union","S7_positions_with_S4_or_S5_rsid"}, "target comparisons")
    for table, detail in cross.items():
        counts = detail["counts"]
        require(counts["target_rsids"] == counts.get("not_observed_in_BLUEPRINT",0) + counts["observed_in_BLUEPRINT"]
                and counts["observed_in_BLUEPRINT"] == sum(counts.get(k,0) for k in keys),
                "complete accounting "+table)
    union = cross["union"]["counts"]
    for name, expected in {
        "S4": (163782,117931,117856,72,3,45851), "S5": (969228,684989,684470,510,9,284239),
        "union": (1051230,743398,742846,542,10,307832),
        "S7_positions_with_S4_or_S5_rsid": (3516,2642,2639,3,0,874),
    }.items():
        observed = cross[name]["counts"]
        require(tuple(observed.get(k,0) for k in ("target_rsids","observed_in_BLUEPRINT","exact_target_position",
                "unmapped","discordant_target_position","not_observed_in_BLUEPRINT")) == expected and
                observed["ambiguous_source_or_target_position"] == observed["multiple_chain_hits"] == 0,
                "complete matching, ambiguous, discordant and absent rsIDs "+name)
    ledger = list(csv.DictReader(io.StringIO(raw[DOC+"STUDY-DISCORDANT.tsv"].decode()), delimiter="\t"))
    require(len(ledger) == len({r["rsid"] for r in ledger}) == union["discordant_target_position"] and
            all(r["rsid"].startswith("rs") and r["BLUEPRINT_hg19_chrom"] == r["lifted_hg38_chrom"] == r["P201_hg38_chrom"]
                and int(r["P201_hg38_pos"])-int(r["lifted_hg38_pos"]) == int(r["P201_minus_lifted_bp"]) != 0
                and r["chain_strand"] in {"+","-"} and {r["REF"],r["ALT"]} <= set("ACGT") for r in ledger),
            "exact per-rsID offsets for every cross-study discordance")
    for name in ("S4","S5"):
        require(sum(name in r["P201_table"].split(",") for r in ledger) ==
                cross[name]["counts"]["discordant_target_position"], "discordant rsID table membership "+name)
    require(study["cases"]["points"]["inputs_by_number_of_mapping_blocks"] == {"0":750,"1":792275} and
            study["cases"]["points"]["strand_of_hits"] == {"+":791989,"-":286} and
            study["cases"]["allele-spans"]["inputs_by_number_of_mapping_blocks"] == {"1":786} and
            study["cases"]["allele-spans"]["strand_of_hits"] == {"+":784,"-":2}, "human point and interval mappings")
    allele = study["GRCh38_reference_allele_check"]
    require(allele == {"SNV":{"forward_REF_match":788217,"forward_ALT_match":2988,"reverse_REF_match":226,
                              "reverse_ALT_match":58,"unmapped":750},
                      "non_SNV":{"reverse_REF_match":2,"forward_REF_match":772,"incomplete_reference_span":12}},
            "independent strand-aware reference alleles and partial spans")
    tss = d["STUDY-TSS"]
    require(set(tss["cells"]) == cells and "Ensembl 110" in tss["assessment"], "TSS sensitivity scope")
    require({c:r["within_250kb"] for c,r in tss["cells"].items()} ==
            {"mono":154860,"neut":109832,"tcel":250609}, "observed cell-type TSS window counts")
    for c in cells:
        indexed = data["source_cells"][c]
        observed = tss["cells"][c]
        require(0 < observed["within_250kb"] <= observed["source_chr22_associations"] <=
                indexed["selected_association_rows"] <= indexed["all_association_rows"] and
                indexed["selected_association_rows"] == study["association_counts"][c+"_selected_associations"],
                "complete chromosome 22 association region "+c)
    return variants, union



def verify_evidence(study):
    report_names = DOCS + ("WORKFLOW-BUILD","WORKFLOW-COORDINATE-REFERENCES","STUDY-PERMUTATION-CHECK","STUDY-FIGURE-SHARING")
    paths = [DOC+n+".json" for n in report_names] + [TOOLS+n for n in DRIVERS]
    paths += [TOOLS+"workflow_environment.py", TOOLS+"study_significance.py", TOOLS+"study_figure_sharing.py",
              TOOLS+"study_discordance.py", TOOLS+"workflow_build_compare.py", TOOLS+"workflow_coordinate_references.py",
              DOC+"STUDY-DISCORDANT.tsv", DOC+"workflow-linux64.lock",
              DOC+"README.md", DOC+"NATIVE.md", DOC+"ORIGINAL.md", DOC+"PAPERS.md"]
    raw, ids = blobs(study, paths)
    reports = {n:json.loads(raw[DOC+n+".json"]) for n in report_names}
    check_build(study, reports["BUILD"])
    final = reports["WORKFLOW-BUILD"]
    compiled = check_successor(study, reports["BUILD"], final)
    live, liveids = blobs(study, compiled)
    require(all(live[p] == compiled[p] for p in compiled if p.startswith("src/") or
            p in {TOOLS+"catalog_compare.py", TOOLS+"catalog_reference.R"}),
            "retained source matches final distribution")
    raw.update(live)
    ids.update(liveids)
    for n in ("NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","STUDY-QUALIFICATION"):
        require(reports[n]["status"] == "PASS" and reports[n]["jar_sha256"] == JAR, n)
    require(reports["WORKFLOW-QUALIFICATION"]["status"] == "PASS" and
            reports["WORKFLOW-QUALIFICATION"]["jar_sha256"] == final["jar_sha256"], "successor vignette")
    for n in ("NATIVE-REFERENCES","ORIGINAL-REFERENCES","ORIGINAL-INSTALLER","STUDY-REFERENCES"):
        require(reports[n]["status"] == "PASS", n)
    check_engines(reports, raw)
    check_workflow(reports, raw)
    coordinate_refs = reports["WORKFLOW-COORDINATE-REFERENCES"]["references"]
    require(len(coordinate_refs) == 3, "three historical workflow coordinate references")
    readbacks(coordinate_refs, "complete_readback")
    check_publication(reports)
    variants, union = check_study(reports, raw)
    return dict(status="PASS", study=study, jar_sha256=final["jar_sha256"], range_qualification_jar_sha256=JAR,
                evidence_sha256={p:sha(v) for p,v in raw.items()},
                evidence_git_blobs=ids, paper_reported_workflow_version="1.26.0",
                validated_rtracklayer_versions=list(EDITIONS), historical_BLUEPRINT_query_replayed=False,
                historical_mashr_replayed=False, vignette_input_rows=65795, vignette_output_rows=65757,
                native_input_rows=87930, native_mapped_pieces=111200, study_points=variants["points"],
                study_allele_spans=variants["allele-spans"], study_coordinate_comparison=union,
                reviewed_study_role="P201 used the Bioconductor liftOver 1.26.0 workflow and its rtracklayer GRanges mapper to convert BLUEPRINT cis-sQTL coordinates from hg19 to hg38 before mashr sharing analysis. The deposited sharing code begins with processed BLUEPRINT data and joins on gene and rsID. P094 separately names the existing rtracklayer engine.",
                study_summary=(f"On the public BLUEPRINT summary panel, Java and both R editions agreed on all ordered hits and missing mappings for {variants['points']:,} coordinate anchors and {variants['allele-spans']:,} allele spans. Of {union['observed_in_BLUEPRINT']:,} shared rsIDs in the Indonesian S4/S5 union, {union['exact_target_position']:,} matched exactly, {union['unmapped']:,} had no chain hit and {union['discordant_target_position']} mapped to a different position. The 1.26.0 GWAS Catalog vignette mapped 65,795 hg38 rows to 65,757 hg19 rows and retained all 37 metadata columns. The historical BLUEPRINT query, chain settings and 312 row-level mashr results were unavailable."))
