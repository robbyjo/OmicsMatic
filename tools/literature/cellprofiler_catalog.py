"""Verify and publish the CellProfiler study roles, original runtime and native intensity measurements."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import schicluster_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d67da12bc590a9a14118344b17390b08fe2d239e"
DIR = "docs/literature/cellprofiler/"
SOURCE, REGISTRY = DIR+"SOURCE-ROLES.json", DIR+"REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/CellProfilerCli.java"
KERNEL = "src/main/java/org/jlinalg/spatial/CellProfilerIntensity.java"
NOTICE = "cellprofiler-image-analysis-notice"
STATUS = "upstream-adapter-validated"
PATTERN = re.compile(r"cell[\s-]*profiler",re.I)
SCOPE = ("Run the original CellProfiler headless image-analysis pipeline on supplied images and inspect its exports. "
         "Native Java measures all 15 Intensity-category features on labeled 2D objects, including object-edge statistics, "
         "mass displacement and the original quartile convention, for one or more channels.")
ACTION = ("Match the project edition, plugins, channel order and intensity scale. P040 reports 4.2.5 and its saved projects "
          "record 4.2.4. P018's WFA project requires manual ROI curation. Use the original curated labels for a "
          "measurement replay and inspect nonfinite values before interpretation.")
USES = {
    "P018": "The authors used custom CellProfiler pipelines to measure microglial soma area, branch counts and skeleton length. They manually curated WFA and parvalbumin regions and quantified integrated intensity on the original images.",
    "P040": "The authors used CellProfiler to crop imaging mass cytometry data for ilastik classification, generate cell masks, and extract staining intensities by cell and channel. The study's three archived projects preserve those distinct stages.",
}
SCOPES = {
    "P018": "The released WFA project identifies the original measurement modules and manual ROI step. Recreating the original cell-level intensities requires the image planes and the authors' curated object labels.",
    "P040": "The public P001_1 image stack, mask and per-cell counts allow direct checks of object area and per-marker means. Recreating upstream segmentation from raw images requires the matching pixel-classifier inputs.",
}
REPORT = {"url":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM2_ESM.pdf",
          "sha256":"5d6f1d1fe9bf38d379a3954816183f7e2fa6c4c485aa11ba4feba71f9285c493","bytes":121471,
          "roles_by_page":{"1":"WFA quantification","2":"microglial morphology"},"editions":["4.2.5","4.2.6"]}

def baseline(name):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT)

def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,upstream=old["upstream"]+1,missing_labels=old["missing_labels"]-1)

def audit(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    expected={"P018":[96,99,135,140],"P040":[27]}
    found,roles={},{}
    for paper in papers:
        pid=paper["paper_id"]
        blob=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(prior.digest(blob)==paper["xml_sha256"],"Frozen XML differs: "+pid)
        xml=ET.fromstring(blob)
        if not PATTERN.search(words(xml)):
            continue
        hits=[p for p in paragraphs(xml) if PATTERN.search(p["text"])]
        found[pid]=[p["paragraph_index"] for p in hits]
        if pid not in expected:
            continue
        use,=[r for r in paper["tools"] if r["tool_id"]=="cellprofiler"]
        main,=[p for p in hits if p["paragraph_index"]==use["evidence_paragraph_index"]]
        def anchor(p):
            return dict(paragraph_index=p["paragraph_index"],section=p["section"],paragraph_sha256=prior.digest(p["text"].encode()))
        require(anchor(main)["paragraph_sha256"]==use["evidence_paragraph_sha256"],"Study anchor differs: "+pid)
        roles[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],
                        primary=anchor(main),supporting=[anchor(p) for p in hits if p is not main],
                        use_summary=USES[pid],paper_specific_coverage=SCOPES[pid])
    require(found==expected,"Unexpected CellProfiler evidence: "+str(found))
    roles["P018"].update(reporting_summary=REPORT,archived_WFA_project_edition="4.2.5")
    roles["P040"].update(article_edition="4.2.5",archived_project_edition="4.2.4",
        archived_stages=["1_prepare_ilastik.cpproj","2_segment_ilastik.cpproj","3_measure_mask.cpproj"],
        projects_commit="c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d")
    return dict(verified_frozen_articles=len(papers),search_pattern=PATTERN.pattern,literal_full_document_and_body_matches=found,
                roles={"cellprofiler":roles})


def qualify_sources(runtime, sources):
    editions = {"4.2.4", "4.2.5", "4.2.6"}
    require(set(runtime["editions"]) == editions, "Original editions differ")
    module_digest = "3fac73fe3eab74f5c54a24599b8b979b3616ff61fdd97cbaf97e066f9d69e1d5"
    for version, record in runtime["editions"].items():
        module, = [value for path, value in record["installed_files"].items()
                   if path.endswith("/cellprofiler/modules/measureobjectintensity.py")]
        require(record["edition"] == version and re.fullmatch(r"[0-9a-f]{64}", record["upstream_manifest_sha256"])
                and module["sha256"] == module_digest, "Original module differs in " + version)
    require(runtime["imc_plugins"]["upstream_commit"] == "a53bb7e1dea60b859d57677ea9a15281fa84d493"
            and runtime["imc_plugin_registry_4_2_4"]["MeasureObjectIntensityMultichannel"] == 4,
            "Original IMC plugin qualification differs")
    summary = sources["P018_reporting_summary"]
    require(summary["cellprofiler_versions"] == REPORT["editions"] and summary["reporting_summary_sha256"] == REPORT["sha256"],
            "Reporting-summary provenance differs")
    sheets = {name: sum(group["n_cells"] for group in groups.values())
              for workbook in sources["P018_published_WFA_intensities"].values()
              for name, groups in workbook["sheets"].items()}
    require(sheets == {"Fig2O_WFA_PV": 822, "ExtendedDataFig6B-WFA": 2178, "Fig3T": 865, "ExtendedDataFig9D": 1919},
            "P018 published cell counts differ")

    morphology = sources["P018_morphology_check"]
    require(morphology["tables"] == 10 and morphology["objects"] == 10754
            and morphology["outside_absolute_tolerance_1e_minus_7"] == 0, "P018 published form factors differ")
    wfa, = [v for k, v in sources["P018_pipeline_archive"].items() if "/WFAAnalysis/" in k]
    pipeline, = wfa["active_pipelines"]
    require(pipeline["cellprofiler_version_in_experiment"] == "4.2.5"
            and "MeasureObjectIntensity" in pipeline["modules"] and "EditObjectsManually" in pipeline["modules"],
            "P018 WFA pipeline differs")
    projects = {"1_prepare_ilastik.cpproj": "CropImage", "2_segment_ilastik.cpproj": "IdentifySecondaryObjects",
                "3_measure_mask.cpproj": "MeasureObjectIntensityMultichannel"}
    require(set(sources["P040_projects"]) == set(projects), "P040 projects differ")
    for path, operation in projects.items():
        rec = sources["P040_projects"][path]
        pipe, = rec["active_pipelines"]
        require(pipe["cellprofiler_version_in_experiment"] == "4.2.4" and pipe["date_revision"] == "424"
                and operation in pipe["modules"] and "c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d" in rec["source_url"],
                "P040 archived project differs: " + path)
    return editions


def qualify_intensities(result, jar, editions):
    cases = result["cases"]
    require(set(cases) == {"uint8", "uint16", "int8", "int16", "uint32", "explicit_divisor", "roi", "zero_roi", "single_plane_float",
                           "float_nan_inf", "nonfinite_clipped", "planes", "no_cells", "full_frame"},
            "Unexpected native intensity control cases")
    require(result["jar_sha256"] == jar and sum(c["objects"] for c in cases.values()) == 109 and cases["no_cells"]["objects"] == 0,
            "Native intensity control package or object count differs")
    for case, rec in cases.items():
        require(rec["intensity_features"] == 15 and set(rec["editions"]) == editions, "Incomplete native case: " + case)
        require(all(v["max_abs_error"] == 0 for v in rec["editions"].values()), "Native comparison differs: " + case)
    for edition in editions:
        require(sum(c["editions"][edition]["matching_nonfinite_values"] for c in cases.values()) == 39,
                "Nonfinite comparisons differ for " + edition)



def qualify_headless(receipt, jar, editions):
    require(receipt["jar_sha256"] == jar
            and set(receipt["original_headless_runs"]) == set(receipt["packaged_headless_runs"]) == editions,
            "Headless comparison is missing a qualified edition")
    for v in editions:
        direct = receipt["original_headless_runs"][v]
        adapter = receipt["packaged_headless_runs"][v]
        require(direct["done"] == adapter["original_done"] == "Complete" and adapter["jar_sha256"] == jar
                and adapter["authored_absolute_export_preserved"] and adapter["input_pipeline_and_image_fingerprints_preserved"],
                "Headless completion or input-preservation check failed for " + v)
        for check in (direct, adapter["exported_pixel_comparison"], adapter["source_to_original_pixels"]):
            require(check["equal_pixels"] == 156 and check["pixel_sha256"] == direct["pixel_sha256"],
                    "A headless export differs for " + v)


def qualify_study(result, jar):
    require(result["status"] == "PASS" and result["jar_sha256"] == jar and result["roi"] == "P001_1"
            and result["objects"] == 1626 and result["channels"] == 40 and result["object_marker_pairs"] == 65040,
            "Published study dimensions, package or qualification differs")

    pixels = result["paper_source"]
    require(pixels["dimensions_cyx"] == [40, 500, 500] and pixels["pixel_roundtrip_exact"]
            and pixels["matching_object_areas"] == 1626 and pixels["source_means_compared"] == 65040
            and pixels["ion_count_range"] == [0, 101], "Published image and assay reconstruction differs")
    exports = result["direct_and_adapter_cell_table"]
    require(exports["rows"] == 1626 and exports["columns"] == 878 and exports["file_bytes_identical"] and exports["all_fields_exact"] and result["runtime_version"] == "4.2.4",
            "Original and packaged full-stack exports differ")
    drivers = {"R_extraction_driver_sha256": "study_extract_p040.R", "measurement_driver_sha256": "study_p040.py",
               "benchmark_driver_sha256": "study_benchmark.py"}
    for key, filename in drivers.items():
        require(prior.digest((ROOT / "tools/literature/cellprofiler" / filename).read_bytes()) == result["audit_sources"][key],
                "Study benchmark driver differs: " + filename)
    for name in ("native", "direct_upstream", "adapter_upstream"):
        run = result[name]
        require(run["status"] == "PASS" and run["area_mismatches"] == run["outside_tolerance"] == 0
                and run["pair_count"] == 65040 and len(run["per_marker"]) == 40, "Incomplete study comparison: " + name)
        require(all(row["pair_count"] == 1626 and row["outside_tolerance"] == 0 for row in run["per_marker"]),
                "Incomplete marker comparison: " + name)
        if name == "native":
            sums = run["integrated_intensity_vs_source_pixel_sums"]
            require(sums["pairs"] == 65040 and sums["unequal"] == 0, "Native per-cell pixel sums differ")
        else:
            shape = run["author_shape_and_neighbors"]
            require(len(shape) == 6 and all(x["pair_count"] == 1626 and x["outside_tolerance"] == 0 for x in shape.values()),
                    "Incomplete shape or neighbor comparisons: " + name)


def qualify():
    filenames = ("BUILD.json", "RUNTIME.json", "STUDY-SOURCES.json", "STUDY-REFERENCE-GCS.json",
                 "STUDY-COMPARISON.json", "ORIGINAL-COMPARISON.json", "HEADLESS-COMPARISON.json", "STUDY-P018-MANUAL.json")
    blobs = {name: (ROOT / DIR / name).read_bytes() for name in filenames}
    build, runtime, sources, reference, study, native, headless, manual = (json.loads(blobs[name]) for name in filenames)
    jar = build["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and build["jar_bytes"] > 0, "Invalid build artifact identity")
    for path, expected in build["sha256_source"].items():
        require(prior.digest((ROOT / path).read_bytes()) == expected, "Build source differs: " + path)
    for name, minimum in (("CellProfilerMeasureCliTest", 4), ("CellProfilerCliTest", 11)):
        suite = build["junit"]["org.jlinalg.cli." + name]
        require(suite["tests"] >= minimum and suite["failures"] == suite["errors"] == suite["skipped"] == 0,
                "Incomplete regression tests: " + name)

    notice = "META-INF/licenses/cellprofiler.txt"
    require(build["sha256_packaged_notice"][notice] == build["sha256_source"]["src/main/resources/" + notice]
            == "40b59a052ee4022a18c7b3e624d5c0309698f0d38370501a83ad189545aecb3d", "Packaged notice differs")
    require(build["packaged_cli_exit_codes"] == {"command_help": 0, "run_help": 0, "measure_help": 0,
            "missing_input": 3, "no_clobber": 2, "unsupported_version": 2}, "Packaged command or failure controls differ")
    classes = build["sha256_packaged_class"]
    for name in ("cli/CellProfilerCli", "cli/CellProfilerMeasureCli", "cli/CellProfilerTiff", "spatial/CellProfilerIntensity"):
        require("org/jlinalg/" + name + ".class" in classes, "Missing packaged class: " + name)
    editions = qualify_sources(runtime, sources)
    require(reference["sha256"] == REPORT["sha256"] and reference["bytes"] == REPORT["bytes"]
            and reference["full_readback_verified"] and reference["generation"], "Unverified reporting-summary reference")
    qualify_intensities(native, jar, editions)
    require(native["headless"] == headless, "Headless receipts differ")
    qualify_headless(headless, jar, editions)

    require(manual["status"] == "EXPECTED_MANUAL_CURATION_STOP" and manual["cli_exit_code"] == 2
            and manual["scientific_outputs"] == 0 and manual["jar_sha256"] == jar and "EditObjectsManually" in manual["diagnostic"]
            and manual["project_sha256"] == sources["P018_pipeline_archive"][manual["project"]]["sha256"]
            and manual["driver_sha256"] == prior.digest((ROOT / "tools/literature/cellprofiler/study_manual_check.py").read_bytes()),
            "P018 manual-curation handling or source project differs")
    qualify_study(study, jar)
    return jar, {name: prior.digest(blob) for name, blob in blobs.items()}


def handover(raw):
    title,summary,rest=raw.decode().split("\n\n",2)
    for text,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        old=text.format(prior.totals()[key])
        require(summary.count(old)==1,"Missing handover count "+old)
        summary=summary.replace(old,text.format(totals()[key]))
    summary=summary.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    old_next="CellProfiler is a candidate for the next image-analysis integration."
    blocks=rest.split("\n\n")
    require(sum(b.startswith(old_next) for b in blocks)==1,"Missing prior CellProfiler queue entry")
    rest="\n\n".join(b for b in blocks if not b.startswith(old_next))
    intro=("CellProfiler supports original image pipelines and native per-object intensity measurement. P040's public "
           "lymph-node field supplied 65,040 published means over 1,626 cells and 40 markers. Java agreed within 5.2 × 10⁻⁹ ion counts. P018's WFA project "
           "requires the curated ROIs to reproduce its historical intensities. [Commands and warnings](cellprofiler/WORKFLOW.md) · "
           "[Paper-specific evidence](cellprofiler/SOURCE-ROLES.json)")
    next_step = ("For pycisTopic, start with the published human developmental chromatin-accessibility studies. "
                 "Compare topic binarization and cell-type-specific accessible regions against a released matrix before "
                 "validating topic fitting. P008 used pseudobulk peaks and LDA model selection, and P094 used facial-development "
                 "metacells. [Study entries](omics-2023-2026/catalog.md)")
    return "\n\n".join((title,summary,intro,next_step,rest)).encode()

def transition(cache):
    before = {k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    fields = [*META[:3],META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*fields,prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    source = audit(cache,papers)
    jar, evidence = qualify()
    source.update(qualified_jar_sha256=jar, technical_receipts_sha256=evidence)
    roles = source["roles"]["cellprofiler"]
    definition, = [d for d in registry if d["id"] == "cellprofiler"]
    item, = [d for d in inventory if d["id"] == "cellprofiler"]
    require(item["implementation_status"] == definition["current_coverage"] == "missing" and set(item["papers"]) == set(roles),
            "Predecessor family status or membership differs")
    definition.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=SCOPE,
                validation_note=ACTION, source_role_qualification=SOURCE, current_documentation=DIR+"WORKFLOW.md",
                current_qualification=DIR+"ORIGINAL-COMPARISON.json", public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1, native_measurement_source=KERNEL)
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:
            continue
        obs, = [t for t in p["tools"] if t["tool_id"]=="cellprofiler"]
        review, = [r for r in ledger["reviews"] if r["tool_id"]=="cellprofiler" and r["doi"]==p["doi"]]
        require(obs["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"], "Review source differs")
        for row in [obs,review]:
            if pid == "P018":
                row.update(reporting_summary_versions=["4.2.5", "4.2.6"], archived_WFA_project_version="4.2.5")
            else:
                row.update(archived_project_version="4.2.4")
            row.update(use_summary=USES[pid], implementation_scope_note=SCOPES[pid],
                       source_role_qualification=dict(record=SOURCE,attribution="individually reviewed primary study"),
                       current_implementation_qualification=SOURCE if pid=="P018" else DIR+"STUDY-COMPARISON.json")
    counts = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(implementation_status_counts=dict(statuses),current_effective_registry=REGISTRY,
                   cellprofiler_source_roles=SOURCE, cellprofiler_qualification=DIR+"ORIGINAL-COMPARISON.json")
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],upstream=counts["upstream"],
        including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Updated catalog census differs")
    after = {k:encode(v) for k,v in zip([*fields,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(source)
    desc = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("CellProfiler image analysis and native intensity measurements",desc,SCOPE,ACTION,"literature/cellprofiler/WORKFLOW.md",NOTICE,prior.NOTICE)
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
