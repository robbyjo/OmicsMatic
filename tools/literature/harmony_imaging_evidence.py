"""Check the pinned Revvity Harmony imaging, export and source-study comparisons."""
import hashlib
import json
import re
from dragen_catalog import raw_git
from paper_role_publication import require

DIR="docs/literature/harmony-imaging/"
STUDY_SCOPES={
    "P046":"The native image command can count contained puncta and report marker-positive nuclei. The original image fields, masks and per-cell Ki67/GFP values were unavailable.",
    "P113":"Four released per-nucleus fluorescence tables were checked for all 40 grouped channel summaries. Original instrument segmentation and relative-threshold settings were unavailable.",
    "P220":"The supplement and notebook agree on the 13 published contrasts and the separate Cas9 baseline. The source well intensities and images needed to repeat the measurement or refit were unavailable."
}

def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}",commit or "") is not None,"Supply a complete scientific Git commit")
    files={}
    def data(path):
        blob=raw_git(commit,path)
        require(bool(blob),"Empty scientific input: "+path)
        files[path]=hashlib.sha256(blob).hexdigest()
        return blob
    def record(name):return json.loads(data(DIR+name+".json"))
    package=record("PACKAGED-VALIDATION")
    jar=package["jar_sha256"]
    require(package["missing_export_status"]=={"status":"skipped","exit_code":3} and set(package["help"])=={"measure","export"},
            "Packaged command validation changed")
    for r in package["tests"].values():
        require(r["tests"]>0 and sum(r[k] for k in ["skipped","errors","failures"])==0,"Packaged regression failed")
    for k in ("HarmonyImagingMeasureTest","HarmonyImagingExportTest","CellProfilerMeasureCliTest"):
        require("org.jlinalg.cli."+k in package["tests"],"Missing regression suite "+k)
    original=record("REFERENCE-COMPARISON")
    export=record("EXPORT-VALIDATION")
    require(export["jar_sha256"]==jar and export["cases"]["objects"]["source_rows_matched"]==5731 and
            export["cases"]["plate"]["source_rows_matched"]==308 and
            export["cases"]["plate"]["source_nuclei_count_sum"]==671679,"Original export comparison changed")
    for mode,source in [("no-nucleus-filter","complete"),("nuclear-area-120-1000","area120to1000")]:
        case=export["author_selections"]["checks"][mode]["matched_author_wells"]
        require(set(case)=={"A02","A03"},"Unexpected source wells")
        for well,r in case.items():
            reference=original["groups"][source][well]
            require(r["cells"]==reference["released_NumberCells"] and float(r["median_nuclear_area_um2"])==reference["released_median"],
                    "Source authors' well summary differs")
    results=record("STUDY-RESULTS")
    require(results["P113"]["source_rows"]==43055 and results["P113"]["numeric_observations"]==55055 and
            results["P113"]["group_metric_summaries"]==40 and len(results["P220"]["comparisons"])==13,"Source studies differ")
    native=record("NATIVE-VALIDATION")
    study=record("STUDY-PACKAGED")
    require(native["jar_sha256"]==study["jar_sha256"]==jar,"Native comparisons used different JARs")
    require(native["status"]=="PASS" and native["historical_paper_image_replays"]==0 and len(native["cases"])==5
            and native["matched_mask_pixels"]==4223040 and native["matched_object_cells"]==4608
            and len(native["same_field_vendor_comparison"])==2,"Image reference comparisons changed")
    fields=native["same_field_vendor_comparison"]
    for well,native_count,vendor_count in (("A01",106,392),("A02",118,449)):
        require(fields[well]["native_threshold_objects"]==native_count and fields[well]["vendor_export_cells"]==vendor_count,
                "Unexpected native or original segmentation count for "+well)
    require(study["status"]=="PASS" and study["distinct_input_rows"]==43055 and
            study["compared_numeric_observations"]==55055 and study["compared_group_summaries"]==40 and
            len(study["panels"])==5,"Packaged study comparisons changed")
    original_refs=record("ORIGINAL-REFERENCES")
    require(original_refs["archive_bytes"]==40379346 and bool(original_refs["gcs"]["generation"]),"Original export reference missing")
    annotations=record("NATIVE-REFERENCES")
    require(annotations["status"]=="PASS" and len(annotations["objects"])==2,"Image and reference mask pins missing")
    study_refs=record("STUDY-REFERENCES")
    require(len(study_refs["objects"])==9 and study_refs["verified_bytes"]==52961397,"Study input pins missing")
    for file in ("CellProfilerTiff","HarmonyImagingCli","HarmonyImagingMeasure","HarmonyImagingRegions","HarmonyImagingExport","HarmonyImagingSelection"):
        data("src/main/java/org/jlinalg/cli/"+file+".java")
    for name in ("verify_export.py","verify_reference_wells.py","published_packaged.py","compare_original_exports.py"):
        data("tools/literature/harmony-imaging/"+name)
    for name in ("NATIVE.md","PAPERS.md","EXPORT.md","ORIGINAL.md"):data(DIR+name)
    detail=("Native Java measures regional fluorescence, border-excluded nuclei and puncta in supported images, and reads original "
            "Harmony plate and object exports. It reproduced the released P113 fluorescence summaries across 43,055 rows. On a "
            "public human-cell reference the two filtered wells matched the authors' cell counts and median nuclear areas under "
            "both published selections. On two original image fields, native threshold segmentation detected 106 and 118 "
            "objects where Harmony reported 392 and 449. Historical licensed imaging workflows remain unverified.")
    return dict(scientific_commit=commit,files_sha256=files,packaged_jar_sha256=jar,qualified_scope=detail,
                study_scopes=STUDY_SCOPES,new_software_family="Revvity Harmony high-content imaging")
