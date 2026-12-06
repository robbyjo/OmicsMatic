"""Compare the two P089 segment sources and audit raw marker frequencies at every original score interval endpoint."""
from bisect import bisect_right
from collections import Counter,defaultdict
from decimal import Decimal
import csv
import math
from pathlib import Path
import subprocess

import openpyxl


def table(path):
    with path.open() as f:
        rows=csv.reader(f,delimiter="\t");next(rows);return list(rows)


def group(rows):
    result=defaultdict(list)
    for name,chrom,start,end,probes,val in rows:
        result[str(name)].append((str(chrom),int(start),int(end),int(probes),Decimal(str(val))))
    return {k:sorted(v) for k,v in result.items()}


def segment_sources(work,repository):
    w=openpyxl.load_workbook(work/"P089-tables.xlsx",read_only=True,data_only=True)
    it=iter(w["Sup Table 3 CNV"].values);next(it)
    source=group(r for r in it if r[0] is not None)
    actual=group(r for name in ("FL_9samples.seg","DHL_8samples.seg") for r in table(repository/name))
    def keyed(data):
        by={tuple(r[:4] for r in values):values for values in data.values()}
        assert len(by)==len(data)
        return by
    first,second=keyed(source),keyed(actual)
    assert first.keys()==second.keys()
    differences=[abs(a[4]-b[4]) for key,rows in first.items() for a,b in zip(rows,second[key])]
    return {"source_rows":len(differences),"archived_input_rows":sum(map(len,actual.values())),
            "unique_tumor_profiles":len(actual),"literal_sample_ids_shared":len(set(source)&set(actual)),
            "complete_profiles_uniquely_matched_by_all_chromosome_start_end_and_marker_counts":len(first),
            "exact_log2_values_after_profile_match":sum(v==0 for v in differences),
            "maximum_absolute_log2_difference":str(max(differences))}


def marker_profile(java,out,repository,label,folder):
    segpath=repository/("FL_9samples.seg" if label=="FL" else "DHL_8samples.seg")
    segments=group(table(segpath)); source=table(folder/"scores.gistic")
    markers=sorted({(int(r[1]),int(r[k])) for r in source for k in (2,3)})
    file=out/(label+"-markers.tsv")
    with file.open("x") as f:
        f.write("marker\tchromosome\tposition\n")
        for i,(chrom,bp) in enumerate(markers,1):f.write(f"m{i}\t{chrom}\t{bp}\n")
    dst=java(label+"-markers",["marker-profile","--segments",segpath,"--markers",file,"--unit","log2",
                                "--amp-threshold","0.4","--del-threshold","0.4","--denominator","cohort"])
    ordered=defaultdict(dict)
    for name,rows in segments.items():
        chroms=defaultdict(list)
        for ch,start,stop,_,val in rows:chroms[ch].append((start,stop,float(val)))
        for ch,ss in chroms.items():ordered[name][ch]=([r[0] for r in ss],ss)
    with (dst/"marker-profile.tsv").open() as f:observed=list(csv.DictReader(f,delimiter="\t"))
    assert len(observed)==len(markers)
    predictions={}
    for i,((chrom,bp),r) in enumerate(zip(markers,observed),1):
        values=[]
        for per in ordered.values():
            starts,ss=per.get("chr"+str(chrom),([],[]));ix=bisect_right(starts,bp)-1
            if ix>=0 and ss[ix][1]>=bp:values.append(ss[ix][2])
        high=[v for v in values if v>.4];low=[-v for v in values if v<-.4]
        assert (r["marker"],int(r["chromosome"]),int(r["position"]))==(f"m{i}",chrom,bp)
        counts=[len(segments),len(values),len(high),len(low)]
        assert [int(r[k]) for k in ("n_cohort","n_covered","amp_count","del_count")]==counts
        freqs=[len(high)/len(segments),len(low)/len(segments)]
        for k,v in zip(("amp_frequency","del_frequency"),freqs):assert math.isclose(float(r[k]),v,abs_tol=1e-12)
        for key,v in (("amp_mean",high),("del_mean",low)):
            if v:assert math.isclose(float(r[key]),sum(v)/len(v),abs_tol=1e-10)
            else:assert r[key]==""
        predictions[chrom,bp]=freqs
    deltas=[abs(float(r[7])-predictions[int(r[1]),int(r[k])][int(r[0]=="Del")]) for r in source for k in (2,3)]
    return {"unique_score_interval_endpoints":len(markers),"cohort_profiles":len(segments),
            "native_marker_positions_counts_frequencies_and_amplitudes_match_independent_seg_lookup":True,
            "source_score_frequency_endpoint_comparisons":len(deltas),"frequencies_within_0_000001_of_original_score_track":sum(v<=1e-6 for v in deltas),
            "maximum_frequency_difference":max(deltas),"raw_seg_thresholds_log2":[-.4,.4],"denominator":"cohort",
            "interpretation":"Raw SEG lookup. Differences from the GISTIC fitted score frequency are retained separately from Java validation."}
