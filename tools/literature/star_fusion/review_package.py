"""Run pinned original and native FFPM calculations and thresholds on authentic deposited predictions."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import subprocess
from review_published import calls


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def read(path):
    return list(csv.DictReader(path.read_text().splitlines(),delimiter="\t"))


def header(path):
    with path.open() as stream:return stream.readline().rstrip("\r\n").split("\t")


def run(stage,operation,jar,upstream):
    inputs=calls(stage/"refs");sources=json.loads((stage/"fragment-counts.json").read_text())
    n={x["file"].replace(".Left.fq.gz","").replace(".readnames.gz",""):x["fragments"] for x in sources}
    assert len(n)==5
    direct=stage/"direct";direct.mkdir(exist_ok=True);data=stage/"data";native=stage/("packaged-final" if operation=="final" else "packaged")
    if operation in ("native","final"):native.mkdir(exist_ok=True)
    def command(args,output=None):
        with (open(output,"wb") if output else open("/dev/null","wb")) as f:subprocess.run(list(map(str,args)),stdout=f,check=True)
    def one(job):
        v,sample,content,rr=job
        key=v+"-"+sample
        per=direct/key;per.mkdir(exist_ok=True)
        raw=data/(key+".tsv");estimated=data/(key+".without-ffpm.tsv")
        if operation=="original":raw.write_bytes(content)
        fragment_depth=n.get(sample,20_000_000)
        result=dict(version=v,source_rows=len(rr),total_fragments=fragment_depth,measured_whole_source=sample in n)
        if v=="1.9.1":
            original=per/"ffpm.tsv"
            if operation=="original":
                with estimated.open("w") as f:
                    cols=[k for k in csv.DictReader(io.StringIO(content.decode()),delimiter="\t").fieldnames if k!="FFPM"]
                    w=csv.DictWriter(f,cols,delimiter="\t",extrasaction="ignore",lineterminator="\n")
                    w.writeheader();w.writerows(rr)
                command(["perl",upstream/"util/incorporate_FFPM_into_final_report.pl",estimated,fragment_depth],original)
            source=read(original)
            def normalized(rec):return [dict(r,FFPM=Decimal(r["FFPM"])) for r in rec]
            assert len(source)==len(rr)
            changes=[(i,rr[i]["FFPM"],x["FFPM"]) for i,x in enumerate(source) if Decimal(x["FFPM"])!=Decimal(rr[i]["FFPM"])]
            result["deposited_ffpm_differences"]=len(changes)
            result["fractional_estimate_rows"]=sum(any(Decimal(r[k])%1 for k in ("est_J","est_S")) for r in rr)
            result["component_differs_from_raw"]=sum(Decimal(r["est_J"])!=Decimal(r["JunctionReadCount"]) or Decimal(r["est_S"])!=Decimal(r["SpanningFragCount"]) for r in rr)
            result["nominal_20million_matches"]=sum(abs(float(r["FFPM"])-(float(r["est_J"])+float(r["est_S"]))/20)<1e-8 for r in rr)
            result["max_abs_source_to_deposit"]=max([abs(float(a)-float(b)) for _,a,b in changes]+[0.])
            if operation in ("native","final"):
                out=native/(key+"-ffpm")
                command(["java","-Xmx192m","-jar",jar,"star-fusion","ffpm","--predictions",estimated,"--total-fragments",fragment_depth,"--out",out])
                assert header(out/"predictions.tsv")==header(original)
                assert normalized(read(out/"predictions.tsv"))==normalized(source),(v,sample,"ffpm")
                result["all_source_ffpm_fields_equal"]=True
        else:
            assert all("est_J" not in x and "est_S" not in x for x in rr)
            differences=[]
            for r in rr:
                j=int(r["JunctionReadCount"]);s=int(r["SpanningFragCount"])
                predicted=round(j/fragment_depth*1e6,4)+round(s/fragment_depth*1e6,4)
                differences.append(abs(predicted-float(r["FFPM"])))
            result["legacy_raw_count_FFPM_discrepancies_gt_1e_minus_8"]=sum(x>1e-8 for x in differences)
        filters={}
        for cut in ("0.1","0.5","1"):
            filtered=Path(str(raw)+".minFFPM."+cut+".pass")
            if operation=="original":command(["perl",upstream/"util/filter_by_min_FFPM.pl",raw,cut])
            oracle=read(filtered);want=[r for r in rr if Decimal(r["FFPM"])>=Decimal(cut)]
            assert oracle==want
            if operation in ("native","final"):
                out=native/(key+"-filter-"+cut)
                command(["java","-Xmx192m","-jar",jar,"star-fusion","filter-ffpm","--predictions",raw,"--min-ffpm",cut,"--out",out])
                assert header(out/"predictions.tsv")==header(filtered)==header(raw)
                assert read(out/"predictions.tsv")==oracle,(v,sample,cut)
            filters[cut]=dict(passed=len(want),failed=len(rr)-len(want),equals_threshold=sum(Decimal(r["FFPM"])==Decimal(cut) for r in rr))
        result["filter"]=filters
        return key,result
    jobs=[(v,s,blob,rows) for v,d in inputs.items() for s,(blob,rows) in d.items()]
    with ThreadPoolExecutor(max_workers=6) as pool:values=dict(pool.map(one,jobs))
    grouped={}
    for v in inputs:
        subset=[r for r in values.values() if r["version"]==v]
        summary=dict(files=len(subset),prediction_rows=sum(r["source_rows"] for r in subset),filter_profiles=len(subset)*3)
        summary["filters"]={cut:{k:sum(r["filter"][cut][k] for r in subset) for k in ("passed","failed","equals_threshold")} for cut in ("0.1","0.5","1")}
        if v=="1.9.1":
            for field in ("deposited_ffpm_differences","fractional_estimate_rows","component_differs_from_raw","nominal_20million_matches"):
                summary[field]=sum(r[field] for r in subset)
            summary["maximum_absolute_FFPM_difference_from_deposit"]=max(r["max_abs_source_to_deposit"] for r in subset)
        else:summary["legacy_raw_count_ffpm_differences"]=sum(r["legacy_raw_count_FFPM_discrepancies_gt_1e_minus_8"] for r in subset)
        grouped[v]=summary
    (stage/"checks"/(operation+"-per-sample.json")).write_text(json.dumps(values,indent=2)+"\n")
    result=dict(status="PASS",original="STAR-Fusion v1.10.1",source_commit="bd4da24434697199c980e5736665dbb1ae525f01",
        source_checksums={s:sha(upstream/"util"/s) for s in ["filter_by_min_FFPM.pl","incorporate_FFPM_into_final_report.pl"]},
        compared_to=operation,profiles=grouped,published_cell_line_samples=len({j[1] for j in jobs}),
        library_depth_observations=sources,fragment_denominator="One complete deposited FASTQ mate counted for each of four validation lines. A fifth complete deposited read-name list was counted independently; the other processed cell lines used the authors' 20 million paired fragments.",
        scored_input_table_rows=sum(len(rr) for _,_,_,rr in jobs),threshold_tests=3*sum(len(rr) for _,_,_,rr in jobs),
        per_fragment_read_identity="Abridged tables do not supply the fragment membership needed for the EM assignment step.")
    if operation in ("native","final"):
        result.update(jar_sha256=sha(jar),source_native_filter_profiles=len(jobs)*3,source_native_ffpm_profiles=len(inputs["1.9.1"]),all_original_fields_equal=True)
    if operation=="final":
        first=json.loads((stage/"REVIEW-COMPARISON.json").read_text())
        assert first["profiles"]==grouped and first["source_checksums"]==result["source_checksums"]
        result.update(initial_jar_sha256=first["jar_sha256"], all_initial_profile_results_identical=True)
    filename={"original":"REVIEW-ORIGINAL.json","native":"REVIEW-COMPARISON.json","final":"REVIEW-FINAL.json"}[operation]
    (stage/filename).write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["original","native","final"]);p.add_argument("root",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--upstream",type=Path,default=Path.home()/".local/opt/omicsmatic/star-fusion/1.10.1")
    a=p.parse_args()
    if a.operation in ("native","final") and not a.jar:p.error("native needs --jar")
    run(a.root.resolve(),a.operation,a.jar.resolve() if a.jar else None,a.upstream.resolve())
