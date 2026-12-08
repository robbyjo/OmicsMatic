"""Compare deposited statistics and observed two-group calls under original and packaged metilene."""
import argparse,bisect,collections,csv,hashlib,json,statistics,subprocess
from pathlib import Path
import re

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def run(root,binary,jar):
    out=root/("verified" if jar else "direct");out.mkdir(exist_ok=False)
    def table(p):
        with p.open() as f:return sorted(tuple(line.rstrip("\n").split("\t")) for line in f if line.strip())
    def scientific(p,mat):
        rows=table(p); data=collections.defaultdict(list)
        with mat.open() as f:
            next(f)
            for line in f:
                c,s,*v=line.rstrip().split("\t");data[c].append((int(s),[float(z) for z in v]))
        positions={c:[i for i,_ in v] for c,v in data.items()};delta=[];n_check=0
        filters=collections.Counter();peak=[]
        for vals in rows:
            assert len(vals)==10,vals
            c=vals[0];s,e=map(int,vals[1:3]);q,d=map(float,vals[3:5]);n=int(vals[5]);a,b=map(float,vals[8:10])
            primary=q<.05 and abs(d)>=.1 and n>=10 and e>s
            strict=q<.01 and abs(d)>.1 and n>=10 and e>s
            filters["passes_discovery"]+=int(primary);filters["passes_signature"]+=int(strict)
            if strict:filters["B_higher" if d>0 else "B_lower"]+=1
            if c not in positions:continue
            lo=bisect.bisect_right(positions[c],s);hi=bisect.bisect_right(positions[c],e)
            if hi-lo!=n:continue
            n_check+=1
            aa=statistics.mean(x for _,v in data[c][lo:hi] for x in v[:3])
            bb=statistics.mean(x for _,v in data[c][lo:hi] for x in v[3:])
            delta.append([abs(aa-a),abs(bb-b),abs((aa-bb)-d)])
            peak.append((abs(d),c,s,e))
        return dict(rows=len(rows),**dict(filters),boundaries_and_CpG_count_verified=n_check,
            maximum_group_A_mean_error=max((err[0] for err in delta),default=None),maximum_group_B_mean_error=max((err[1] for err in delta),default=None),
            maximum_group_difference_error=max((err[2] for err in delta),default=None),
            largest_absolute_difference=max(peak,default=None),file_sha256=digest(p))
    checks={}
    prof=[("discover",f"chr21-depth{depth}.tsv",None) for depth in (5,31)]
    prof+=[("regions",f"S8-depth{depth}.tsv",f"S8-{coords}.bed") for depth in (5,31) for coords in ("as-bed","one-based-inclusive")]
    contigs={r[0] for r in list(csv.reader((root/"S8-depth31.tsv").open(),delimiter="\t"))[1:]}
    for coord in ("as-bed","one-based-inclusive"):
        full=root/f"S8-{coord}.bed";selected=[line for line in full.read_text().splitlines() if line.split("\t")[0] in contigs]
        assert len(contigs)==11 and len(selected)==357
        restricted=root/f"S8-{coord}-observed-contigs.bed";restricted.write_text("\n".join(selected)+"\n")
        prof.append(("regions","S8-depth31.tsv",restricted.name))
    for mode,mat,bed in prof:
        matrix=root/mat;name=Path(mat).stem+("-"+Path(bed).stem if bed else "");region_args=["-B",str(root/bed)] if bed else []
        raw=out/(name+".tsv")
        if jar:
            new=out/name
            cmd=["java","-jar",str(jar),"metilene","original-"+mode,"--matrix",str(matrix),"--group-a","Bcell","--group-b","Mono","--min-cpgs","10","--min-diff","0.1","--max-distance","300","--threads","1","--adjust","bonferroni","--seed","26061981","--valley","0.7","--executable",str(binary),"--out",str(new)]
            if bed:cmd+=["--regions",str(root/bed)]
            subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
            raw=new/"original.tsv"
            assert table(raw)==table(root/"direct"/(name+".tsv"))
        else:
            cmd=[str(binary),"-a","Bcell","-b","Mono","-m","10","-d","0.1","-M","300","-t","1","-c","1","-s","26061981","-v","0.7","-f","2" if bed else "1",*region_args,str(matrix)]
            with raw.open("w") as stdout,(out/(name+".stderr")).open("w") as stderr:
                subprocess.run(cmd,check=True,stdout=stdout,stderr=stderr)
        checks[name]=scientific(raw,matrix)
        log=raw.parent/"source.log" if jar else (out/(name+".stderr"))
        matches=re.findall(r"Number of Tests:\s*(\d+)",log.read_text())
        assert len(matches)==1
        checks[name]["upstream_reported_tests"]=int(matches[0])
        if jar:
            checks[name]["original_unmodified_row_identity"]=True
            if not checks[name]["rows"]:
                warn=(new/"WARNINGS.md").read_text()
                checks[name]["no_result_warning_verified"]="reported no results after 11 tests" in warn
                assert checks[name]["no_result_warning_verified"]
                check_full=bed and "observed-contigs" not in bed
                checks[name]["absent_contig_warning_verified"]="241 BED intervals span 12 contigs absent from the matrix" in warn
                assert checks[name]["absent_contig_warning_verified"]==bool(check_full)
            for profile,alpha,strict in [("p174",.01,True),("p174-discovery",.05,False)]:
                screened=out/(name+"-"+profile)
                subprocess.run(["java","-jar",str(jar),"metilene","filter","--profile",profile,"--calls",str(raw),"--out",str(screened)],check=True,stdout=subprocess.DEVNULL)
                expected=[r for r in table(raw) if float(r[3])<alpha and int(r[5])>=10 and int(r[2])>int(r[1]) and (abs(float(r[4]))>.1 if strict else abs(float(r[4]))>=.1)]
                assert table(screened/"filtered.tsv")==sorted(r[:6]+r[8:] for r in expected)
                checks[name][profile+"_native_filtered_rows"]=len(expected)
    if jar:
        for profile in ("p174","p174-discovery"):
            new=out/("S8-"+profile)
            subprocess.run(["java","-jar",str(jar),"metilene","filter","--profile",profile,"--calls",str(root/"S8-source-units.tsv"),"--out",str(new)],check=True,stdout=subprocess.DEVNULL)
            vals=table(new/"filtered.tsv");assert vals==sorted(r[:6]+r[8:] for r in table(root/"S8-source-units.tsv"))
            checks["S8-"+profile]=dict(selected_rows=len(vals),all_eight_output_fields_equal=True)
    receipt="STUDY-PACKAGE" if jar else "STUDY-ATLAS"
    (root/(receipt+".json")).write_text(json.dumps(dict(status="PASS",upstream_sha256=digest(binary),jar_sha256=digest(jar) if jar else None,profiles=checks),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--binary",type=Path,required=True);p.add_argument("--jar",type=Path)
    a=p.parse_args();run(a.root.resolve(),a.binary.resolve(),a.jar.resolve() if a.jar else None)
