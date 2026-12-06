"""Qualify native scHiCluster single-cell imputation against the frozen 250-paper review."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import fasttree_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "c0d2a1f85bf34229e57137a549dbf71a25070621"
DIR = "docs/literature/schicluster/"
SOURCE, REGISTRY = DIR + "SOURCE-ROLES.json", DIR + "REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/ScHiClusterCli.java"
KERNEL = "src/main/java/org/jlinalg/hic/ScHiClusterImputation.java"
NOTICE = "schicluster-cis-imputation-notice"
STATUS = "native-subset-validated"
PATTERN = re.compile(r"sc[\s-]*hi[\s-]*cluster", re.I)
SCOPE = ("Native Java reads raw cis counts from fixed-resolution Cooler groups, including single cells in scool files. "
         "It applies scHiCluster 1.3.2 Gaussian smoothing, random walk with restart and symmetric normalization, "
         "and writes a float32 Cooler with window-level convergence diagnostics.")
ACTION = ("Inspect windows that reached the 30-iteration limit. For study reconstruction, filter cis contacts at "
          "greater than 2,500 bp before binning and use the reported distances. The studies did not specify the historical "
          "imputation window and step sizes. P053 group loop calling requires separate inputs.")
USES = {
    "P053": "The authors imputed single-cell cis maps in four mammalian neocortices with scHiCluster 1.3.2 at 100, 25 and 10 kb. They also called loops in aggregated groups with call_loop at 10 kb.",
    "P061": "The authors used scHiCluster 1.3.2 to smooth single-cell cis matrices and apply random walk with restart. The 100, 25 and 10 kb maps supported compartment, domain-boundary and variable-interaction analyses, respectively.",
}
SCOPES = {
    "P053": "Java and upstream were compared on complete mouse chromosome 19 for one released motor-cortex cell at all three resolutions. The cluster-level loop call remains pending. Its upstream group moment matrices are required.",
    "P061": "Java and upstream were compared on complete mouse chromosome 19 for a separate identified atlas cell at all three resolutions. Subclass compartments, TopDom boundaries and variable-interaction statistics remain downstream of this command.",
}

def baseline(name):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1, missing_labels=old["missing_labels"]-1)

def audit(cache, papers):
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    expected = {"P053":[57,60], "P061":[58,84,109,114]}
    found, roles = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(raw) == paper["xml_sha256"], "Frozen XML changed for "+pid)
        xml = ET.fromstring(raw)
        if not PATTERN.search(words(xml)):
            continue
        hits = [p for p in paragraphs(xml) if PATTERN.search(p["text"])]
        found[pid] = [p["paragraph_index"] for p in hits]
        if pid not in expected:
            continue
        obs, = [t for t in paper["tools"] if t["tool_id"] == "schicluster"]
        main, = [p for p in hits if p["paragraph_index"] == obs["evidence_paragraph_index"]]
        require(digest(main["text"].encode()) == obs["evidence_paragraph_sha256"] and "1.3.2" in main["text"], "Study method or version differs for "+pid)
        def anchor(p):
            return dict(paragraph_index=p["paragraph_index"], section=p["section"], paragraph_sha256=digest(p["text"].encode()))
        roles[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                          primary=anchor(main), supporting=[anchor(p) for p in hits if p is not main],
                          version_reported="1.3.2", use_summary=USES[pid], paper_specific_coverage=SCOPES[pid])
    require(found == expected, "Unexpected scHiCluster evidence: "+str(found))
    return dict(verified_frozen_articles=len(papers), search_pattern=PATTERN.pattern,
                literal_full_document_and_body_matches=found, roles={"schicluster":roles})

def handover(raw):
    title, summary, rest = raw.decode().split("\n\n", 2)
    for text, key in [("**{} tool families**","scoped_families"), ("{} native Java families","native"), ("{} missing labels","missing_labels")]:
        old = text.format(prior.totals()[key])
        require(summary.count(old) == 1, "Missing handover count "+old)
        summary = summary.replace(old, text.format(totals()[key]))
    summary = summary.replace(prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))
    note = ("scHiCluster 1.3.2 single-cell cis imputation is available in Java. Comparisons cover one named public mouse "
            "cell per paper and the full length of chromosome 19 at 100, 25 and 10 kb. All 1,481,425 scores and their coordinates matched upstream exactly. The original studies' window and "
            "step sizes remain unknown. P053 group-level loop calling still needs the group moment matrices. "
            "[Command and warnings](schicluster/WORKFLOW.md) · [Study comparisons](schicluster/STUDY-COMPARISON.json)")
    next_step = ("CellProfiler is a candidate for the next image-analysis integration. The P040 lymph-node study provides "
                 "its analysis projects, images and segmentation masks. Begin with one complete image and compare its "
                 "segmentation and per-cell measurements against the authors' release. [P040 source data](https://doi.org/10.5281/zenodo.20038486)")
    return "\n\n".join((title,summary,note,next_step,rest)).encode()

def qualify():
    names = ("BUILD","RUNTIME","REFERENCE-GCS","ORIGINAL-COMPARISON","STUDY-INPUTS","STUDY-COMPARISON",
             "STUDY-REFERENCE-GCS","STUDY-LOOP-TABLES")
    raw = {key:(ROOT/DIR/(key+".json")).read_bytes() for key in names}
    ev = {k:json.loads(value) for k,value in raw.items()}
    b, original, study = ev["BUILD"], ev["ORIGINAL-COMPARISON"], ev["STUDY-COMPARISON"]
    jar = b["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and original["jar_sha256"] == study["jar_sha256"] == jar, "Package identities differ")
    tests = b["junit"]
    require({k:v["tests"] for k,v in tests.items()} == {"org.jlinalg.hic.ScHiClusterImputationTest":8,
              "org.jlinalg.cli.ScHiClusterCliTest":4} and all(v[k]==0 for v in tests.values() for k in ("failures","errors","skipped"))
            and b["packaged_cli_exit_codes"]=={"command_help":0,"impute_help":0,"missing_input":3,"retry_existing_dir":2,
                "unrecognized_option":2}, "Focused package controls missing")
    require({ENTRY,KERNEL,"build.gradle","src/main/java/org/jlinalg/cli/ScHiClusterCooler.java",
             "src/main/java/org/jlinalg/cli/ScHiClusterCoolerWriter.java"}.issubset(b["sha256_source"])
            and all(digest((ROOT/k).read_bytes()) == v for k,v in b["sha256_source"].items()), "Tested source differs")
    runtime = ev["RUNTIME"]
    require(runtime["version"] == original["original_version"] == "1.3.2" and runtime["upstream_modified"] is False and
            runtime["source_commit"] == "300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6", "Original execution identity differs")
    refs=ev["REFERENCE-GCS"]["public_release_archives"]
    require(len(refs)==5 and all(r["full_generation_readback_verified"] and r["restore"] and str(r["generation"]).isdigit()
                                for r in refs.values()), "Missing upstream source recovery")
    cases=original["comparisons"]
    required={"default","whole_multichrom","float_counts","mcool_level_20k","asymmetric_square","logscale","no_gaussian",
              "different_sigma","fractional_kernel_api","whole_restart_one","fixed_iteration_cap","window_equal_length",
              "chunk_exact","chunk_remainder","chunk_cutoff","chunk_diagonal","dist_floor","empty_contacts","one_bin",
              "strict_cutoff_equal_one","zero_surviving_entries","scool_first","scool_second"}
    require(required.issubset(cases) and all(r["coordinates_and_bin_boundaries_exact"] for r in cases.values())
            and cases["strict_cutoff_equal_one"]["pixels"] == cases["zero_surviving_entries"]["pixels"] == 0,
            "Structural matrix comparisons incomplete")
    require(all(r["recognized_by_cooler"] and r["scalar_text_attributes_decoded"] and r["bin1_and_chrom_offsets_exact"]
                and r["direct_hdf_max_abs_error"]==r["merged_cool_max_abs_error"]==0 for r in cases.values()) and
            sum(r["pixels"] for r in cases.values())==4554 and sum(len(r["matrix_queries"]) for r in cases.values())==52,
            "Original Cooler values, lookup indexes or genomic region queries differ")
    require(original["absolute_tolerance"] == 2e-6 and original["relative_tolerance"] == 2e-5, "Original tolerance changed")
    ref=ev["STUDY-REFERENCE-GCS"]
    require(ref["full_readback_verified"] and ref["restore"] and ref["bytes"]==331 and
            ref["sha256"]==ev["STUDY-INPUTS"]["chromosome_sizes"]["sha256"], "Study reference recovery differs")
    inputs=ev["STUDY-INPUTS"]["cells"]
    require(set(inputs)==set(USES) and len({v["cell"] for v in inputs.values()})==2, "Study cell identities differ")
    comparisons = study["comparisons"]
    require({(r["paper"],r["resolution"]) for r in comparisons} == {(p,s) for p in USES for s in (100000,25000,10000)}
            and len(comparisons)==6, "Study cases incomplete")
    for r in comparisons:
        res=r["resolution"]
        require(r["passed"] and r["outside_tolerance"]==r["original_only"]==r["java_only"]==0 and
                r["java_nnz"]==r["original_nnz"]==r["compared_union"] and r["original_nnz"]>0 and r["max_abs_error"]==0 and
                r["bins"]==inputs[r["paper"]]["chr19_pixels"][str(res)]["bins"] and
                r["cell"]==inputs[r["paper"]]["cell"] and r["absolute_tolerance"]==2e-6 and r["relative_tolerance"]==2e-5,
                "Unequal or missing study comparison for "+r["paper"]+" "+str(res))
    require(study["driver_sha256"]==digest((ROOT/"tools/literature/schicluster/study_validate.py").read_bytes())
            and study["chromosome"]=="chr19" and study["length_bp"]==61431566, "Study reconstruction provenance differs")
    require(sum(r["compared_union"] for r in comparisons)==1481425, "Unexpected study comparison size")
    loops=ev["STUDY-LOOP-TABLES"]["tables"]
    require({r["species"]:r["unique_loop_ids"] for r in loops}=={"human":515049,"macaque":790060,"marmoset":640388,"mouse":449128}
            and all(r["unique_loop_ids"]==r["data_rows"] for r in loops), "Reported downstream loop tables differ")
    return jar,{k:digest(v) for k,v in raw.items()}

def transition(cache):
    before = {k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    fields = [*META[:3],META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*fields,prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    source = audit(cache,papers)
    jar, evidence = qualify()
    source.update(qualified_jar_sha256=jar, technical_receipts_sha256=evidence)
    roles = source["roles"]["schicluster"]
    definition, = [d for d in registry if d["id"] == "schicluster"]
    item, = [d for d in inventory if d["id"] == "schicluster"]
    require(item["implementation_status"] == definition["current_coverage"] == "missing" and set(item["papers"]) == set(roles),
            "Predecessor family status or membership differs")
    definition.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=SCOPE,
                validation_note=ACTION, source_role_qualification=SOURCE, current_documentation=DIR+"WORKFLOW.md",
                current_qualification=DIR+"ORIGINAL-COMPARISON.json", public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:
            continue
        obs, = [t for t in p["tools"] if t["tool_id"]=="schicluster"]
        review, = [r for r in ledger["reviews"] if r["tool_id"]=="schicluster" and r["doi"]==p["doi"]]
        require(obs["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"], "Review source differs")
        obs["version_reported_near_name"]="1.3.2"
        review["version_reported"]="1.3.2"
        for row in [obs,review]:
            row.update(use_summary=USES[pid], implementation_scope_note=SCOPES[pid],
                       source_role_qualification=dict(record=SOURCE,attribution="individually reviewed primary study"),
                       current_implementation_qualification=DIR+"STUDY-COMPARISON.json")
    counts = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(implementation_status_counts=dict(statuses),current_effective_registry=REGISTRY,
                   schicluster_source_roles=SOURCE, schicluster_qualification=DIR+"ORIGINAL-COMPARISON.json")
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],native=counts["native"],
        including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Updated catalog census differs")
    after = {k:encode(v) for k,v in zip([*fields,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(source)
    desc = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("Native scHiCluster contact imputation",desc,SCOPE,ACTION,"literature/schicluster/WORKFLOW.md",NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,roles)],None,notice))
    after[HANDOVER] = handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after

if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--apply",action="store_true")
    args=cli.parse_args()
    previous,current=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,previous,current,args.apply)
    print(json.dumps(totals(),sort_keys=True))
