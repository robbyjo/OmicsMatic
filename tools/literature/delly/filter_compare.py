"""Compare native and original filtering, preserving missing panel frequencies."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter,defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess

from filter_original import TYPES,PROFILES,digest,table,expected


def open_vcf(p):
    return gzip.open(p,"rt") if p.name.endswith(".gz") else p.open()


def panel_index(path):
    groups=defaultdict(list)
    with gzip.open(path,"rt") as f:
        assert f.readline().rstrip().split("\t")==["chrom","pos","end","svtype","gnomad_id","af","an"]
        for row in f:
            chrom,pos,end,kind,source,af,an=row.rstrip().split("\t")
            groups[(chrom,kind)].append((int(pos),int(end),source,float(af),int(an)))
    result={}
    for axis,values in groups.items():
        values.sort()
        result[axis]=([v[0] for v in values],values)
    return result


def find_match(index,chrom,pos,end,kind):
    starts,values=index.get((chrom,kind),([],[]))
    candidates=[]
    for a,b,source,af,an in values[bisect_left(starts,pos-100):bisect_right(starts,pos+100)]:
        overlap=max(0,min(b,end)-max(a,pos)+1)
        if abs(b-end)<=100 and min(overlap/(end-pos+1),overlap/(b-a+1))>=.9:
            candidates.append((a,b,source,af,an))
    exact=[v for v in candidates if v[:2]==(pos,end)]
    if len(exact)==1:return "exact",exact[0]
    if len(exact)>1 or len(candidates)>1:return "ambiguous",None
    if candidates:return "near",candidates[0]
    return "unmatched",None


def paper_inputs(root,ref):
    index=panel_index(ref)
    sources=json.loads((root/"cohorts.json").read_bytes())
    result={}
    for cohort,c in sources.items():
        directory=root/"panel"/cohort
        directory.mkdir(exist_ok=True,parents=True)
        vcf=Path(c["vcf"]);reasons=Counter();classes=Counter();posfreq=Counter()
        accepted={};expected_by_mode={m:[] for m in ("delly","sum","dv","rv")}
        for data,info,g in table(vcf):
            kind=info["SVTYPE"]
            chrom=data[0] if data[0].startswith("chr") else "chr"+data[0]
            if kind not in ("DEL","DUP","INV") or "END" not in info:
                reasons["no_eligible_interval"]+=1;continue
            m,v=find_match(index,chrom,int(data[1]),int(info["END"]),kind)
            reasons[m]+=1
            if v is None:continue
            if info.get("MAPQ") in (None,"."):
                reasons["matched_without_mapq"]+=1;continue
            identifier=data[2];assert identifier not in accepted
            accepted[identifier]=(m,*v);classes[kind]+=1;posfreq["above_0.05" if v[3]>.05 else "at_or_below_0.05"]+=1
            for mode in expected_by_mode:
                def support(stats):
                    dv=int(stats["DV"]);rv=int(stats["RV"])
                    if mode=="sum":return dv+rv
                    if mode=="dv":return dv
                    if mode=="rv" or "PRECISE" in info:return rv
                    return dv
                if support(g[c["tumor"]])>=2 and support(g[c["normal"]])<=1 and int(info["MAPQ"])>=15 and v[3]<=.05:
                    expected_by_mode[mode].append(identifier)
        with open_vcf(vcf) as stream,(directory/"population-matched.vcf").open("w") as out:
            for row in stream:
                if row.startswith("#") or row.split("\t",3)[2] in accepted:out.write(row)
        with (directory/"panel.tsv").open("w") as f,(directory/"source-matches.tsv").open("w") as g:
            f.write("id\tpanel_af\n");g.write("id\tmatch\tpos\tend\tgnomad_id\taf\tan\n")
            for k,v in accepted.items():
                f.write(k+"\t"+str(v[4])+"\n");g.write("\t".join(map(str,(k,*v)))+"\n")
        for k,ids in expected_by_mode.items():(directory/(k+".ids")).write_text("".join(i+"\n" for i in ids))
        result[cohort]=dict(matching=dict(reasons),matched_tested=len(accepted),matched_by_class=dict(classes),panel_frequency=dict(posfreq),
                            independently_passed={k:len(v) for k,v in expected_by_mode.items()})
    (root/"FILTER-PANEL.json").write_text(json.dumps(dict(status="PASS",public_frequency_reference_sha256=digest(ref),cohorts=result),indent=2)+"\n")


def run(args):
    x=subprocess.run([str(a) for a in args],capture_output=True,text=True)
    if x.returncode:raise ValueError(str(args[-1])+": "+x.stderr[-650:])
    return x


def java_replay(root,jar,java,package_dir="package",report="FILTER-COMPARISON.json"):
    source=json.loads((root/"cohorts.json").read_bytes());orig=json.loads((root/"FILTER-ORIGINAL.json").read_bytes())
    panel=json.loads((root/"FILTER-PANEL.json").read_bytes());checks={}
    for cohort,c in source.items():
        rows={}
        for profile,params in PROFILES.items():
            for typ in TYPES:
                case=profile+"-"+typ;out=root/package_dir/cohort/case
                extra=["--pass-only","true"] if profile=="pass" else []
                if profile=="support-sensitivity":extra=["--min-size","1","--min-af",".1","--max-control-af",".05","--min-genotyped","1","--min-coverage","4"]
                run([java,"-jar",jar,"delly","somatic-filter","--vcf",c["vcf"],"--samples",root/"direct"/cohort/"samples.tsv","--svtype",typ,*extra,"--out",out])
                actual=list(table(out/"calls.vcf"));direct=[s.split("\t") for s in (root/"direct"/cohort/(case+".tsv")).read_text().splitlines()]
                assert [d[2] for d,i,g in actual]==[s[0] for s in direct]
                for (d,i,g),(_,flag,rd) in zip(actual,direct):
                    assert i["SOMATIC"] is True and flag=="1" and math.isclose(float(i["RDRATIO"]),float(rd),rel_tol=6e-6,abs_tol=5e-7)
                rows[case]=dict(input=orig["cohorts"][cohort]["input_records"],selected=len(actual),ordered_ids_and_somatic_flags_equal=True,all_rd_ratios_agree_at_original_precision=True)
        directory=root/"panel"/cohort
        with (directory/"panel.tsv").open() as f: matched={r["id"] for r in csv.DictReader(f,delimiter="\t")}
        papers={}
        for mode in ("delly","sum","dv","rv"):
            out=root/package_dir/cohort/("paper-"+mode)
            run([java,"-jar",jar,"delly","p042-filter","--vcf",c["vcf"],"--tumor",c["tumor"],"--normal",c["normal"],"--panel-file",directory/"panel.tsv","--support-mode",mode,"--out",out])
            ids=[d[2] for d,i,g in table(out/"calls.vcf")];want=(directory/(mode+".ids")).read_text().splitlines()
            assert ids==want
            with (out/"evidence.tsv").open() as handle:
                audit=list(csv.DictReader(handle,delimiter="\t"))
            want_set=set(want)
            decisions=Counter(r["decision"] for r in audit)
            assert all(r["decision"]==("PASS" if r["id"] in want_set else "REJECT" if r["id"] in matched else "UNTESTABLE") for r in audit)
            tested=panel["cohorts"][cohort]["matched_tested"]
            assert decisions["PASS"]==len(ids) and decisions["REJECT"]==tested-len(ids)
            assert decisions["UNTESTABLE"]==orig["cohorts"][cohort]["input_records"]-tested
            papers[mode]=dict(untestable=decisions["UNTESTABLE"],rejected=decisions["REJECT"],population_matched=panel["cohorts"][cohort]["matched_tested"],passed=len(ids),ordered_selected_ids_equal=True)
        checks[cohort]=dict(historical=rows,p042_population_sensitivity=papers)
    (root/report).write_text(json.dumps(dict(status="PASS",jar_sha256=digest(jar),cohorts=checks),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);sub=p.add_subparsers(dest="operation",required=True)
    sub.add_parser("panel").add_argument("reference",type=Path);ja=sub.add_parser("replay");ja.add_argument("jar",type=Path);ja.add_argument("--java",default="java");ja.add_argument("--package-dir",default="package");ja.add_argument("--report",default="FILTER-COMPARISON.json")
    opt=p.parse_args()
    if opt.operation=="panel":paper_inputs(opt.root,opt.reference)
    else:java_replay(opt.root,opt.jar,opt.java,opt.package_dir,opt.report)
