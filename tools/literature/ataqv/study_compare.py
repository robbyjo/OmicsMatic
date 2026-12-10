"""Compare unmodified ataqv 1.0.0 JSON to the original adapter and native per-library outputs."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
from study_prepare import digest
from study_runs import MASKS


def read_json(path):
    with path.open() as f:return json.load(f)[0]


def rows(path):
    with path.open() as f:yield from csv.DictReader(f,delimiter="\t")


def validate(case,direct,original,native):
    source=read_json(direct/(case+".json"));packed=read_json(original/case/"metrics.json")
    expected=source["metrics"]; observed=packed["metrics"]
    if expected!=observed:raise ValueError("Original scientific JSON differs for "+case+": "+str([k for k in expected if expected[k]!=observed[k]]))
    n,=rows(native/case/"metrics.tsv")
    cols=[k for k in n if k in expected and type(expected[k]) is int]
    diffs={k:abs(int(n[k])-expected[k]) for k in cols}
    if any(diffs.values()):raise ValueError("Native integer counter differs for "+case+": "+str({k:v for k,v in diffs.items() if v}))
    ps=expected["peaks"];lookup={r[0]:r[1:] for r in ps}
    if len(lookup)!=len(ps):raise ValueError("Duplicate original P187 peak IDs")
    order=True;npeaks=0
    for i,r in enumerate(rows(native/case/"peaks.tsv")):
        name=r["name"];v=lookup.pop(name)
        if v!=[int(r["overlapping_hqaa"]),int(r["territory"])]:raise ValueError("Native peak differs for "+case+" "+name)
        order &=name==ps[i][0];npeaks+=1
    if lookup:raise ValueError("Missing native peaks for "+case)
    read_fraction=expected["hqaa_in_peaks"]/expected["hqaa"]
    frac_error=abs(float(n["frip"])-read_fraction)
    percent_error=abs(float(n["hqaa_overlapping_peaks_percent"])-expected["hqaa_overlapping_peaks_percent"])
    tss_max=0.;size=0;scalar_error=None
    if expected["tss_coverage"] is not None:
        profile=list(rows(native/case/"tss-profile.tsv"))
        for (i,value),row in zip(expected["tss_coverage"],profile,strict=True):
            if int(row["profile_position"])!=i:raise ValueError("TSS profile coordinate mismatch")
            delta=abs(float(row["normalized_coverage"])-value)
            if not math.isfinite(delta):raise ValueError("Unresolved nonfinite TSS value")
            tss_max=max(tss_max,delta);size+=1
        scalar_error=abs(float(n["tss_enrichment"])-expected["tss_enrichment"])
    if max([frac_error,percent_error,tss_max,scalar_error or 0])>1e-9:
        raise ValueError("Native fractional output differs for "+case)
    return {"original_metrics_fields":len(expected),"original_adapter_scientific_fields_identical":True,
            "native_matched_integer_fields":len(cols),"native_matched_peak_rows":npeaks,"same_peak_order":order,
            "matched_tss_positions":size,"max_abs_normalized_profile_error":tss_max,
            "tss_enrichment_abs_error":scalar_error,"source_tss_enrichment":expected["tss_enrichment"] if size else None,
            "hqaa":expected["hqaa"],"total_reads":expected["total_reads"],"assignments_in_peaks":expected["hqaa_in_peaks"],
            "source_peak_assignment_fraction":read_fraction,"frip_abs_error":frac_error,"raw_percentage_abs_error":percent_error}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();root=a.root
    case_names=["all-consensus","selected-consensus",*["selected-"+x for x in MASKS]]
    pooled={n:validate(n,root/"direct",root/"final-original",root/"final-native") for n in case_names}
    by_type=defaultdict(list)
    for g in json.loads((root/"pseudobulk/cases.private.json").read_text()):
        typ=g["cell_type"]
        if typ=="B-cells":continue
        by_type[typ].append(validate(g["case"],root/"donor-direct",root/"donor-original",root/"donor-native"))
    groups={}
    for typ,rr in by_type.items():
        groups[typ]={"donor_libraries":len(rr),"total_source_reads":sum(v["total_reads"] for v in rr),
            "hqaa":sum(v["hqaa"] for v in rr),"peak_assignments":sum(v["assignments_in_peaks"] for v in rr),
            "grouped_peak_assignment_fraction":sum(v["assignments_in_peaks"] for v in rr)/sum(v["hqaa"] for v in rr),
            "median_library_peak_assignment_fraction":statistics.median(v["source_peak_assignment_fraction"] for v in rr),
            "libraries_with_matched_tss_profiles":sum(v["matched_tss_positions"]>0 for v in rr)}
    all_cases=list(pooled.values())+[q for rr in by_type.values() for q in rr]
    report={"status":"PASS","jar_sha256":digest(a.jar),"driver_sha256":digest(Path(__file__)),
        "source":"Original ataqv 1.0.0 source tag 0c9571f6fd50cb31482c90e407e6f0b95843b028",
        "pooled_cases":len(pooled),"donor_celltype_cases":sum(map(len,by_type.values())),
        "all_original_adapter_scientific_records_exact":all(r["original_adapter_scientific_fields_identical"] for r in all_cases),
        "all_compared_native_integer_values_exact":sum(r["native_matched_integer_fields"] for r in all_cases),
        "all_matched_peak_rows":sum(r["native_matched_peak_rows"] for r in all_cases),"cases_same_peak_order":sum(r["same_peak_order"] for r in all_cases),
        "TSS_profiles":sum(r["matched_tss_positions"]>0 for r in all_cases),"TSS_positions":sum(r["matched_tss_positions"] for r in all_cases),
        "maximum_absolute_profile_error":max(r["max_abs_normalized_profile_error"] for r in all_cases),
        "maximum_absolute_scalar_TSS_error":max(r["tss_enrichment_abs_error"] or 0 for r in all_cases),
        "maximum_absolute_native_peak_fraction_error":max(r["frip_abs_error"] for r in all_cases),
        "maximum_absolute_reported_percentage_error":max(r["raw_percentage_abs_error"] for r in all_cases),
        "pooled_map_and_mask_results":pooled,"donor_library_summaries_by_cell_type":groups,
        "barcode_join":json.loads((root/"pseudobulk/PSEUDOBULK-JOIN.json").read_text()),
        "scope":"Bounded re-alignment of the first one million published paired ATAC spots in one lane and well. Primary genomic reads and technical index join are measured. The native and original comparisons use the same BAM and peak/TSS references. No study-author historical pseudobulk ataqv JSON or numerical per-library output was located."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
