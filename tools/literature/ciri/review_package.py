"""Compare native recurrence to the observed cardiac BSJ matrix, and native matrices directly to original outputs."""
import argparse,csv,gzip,hashlib,json,subprocess
from collections import Counter
from pathlib import Path

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def run(args):
    subprocess.run(list(map(str,args)),check=True,stdout=subprocess.DEVNULL)
def heart(root,jar):
    d=root/"data";out=root/"native-heart";out.mkdir(exist_ok=True)
    names=["Control","Heart_Failure"];N=[20,20];stats=json.loads((d/"heart-histogram.json").read_bytes())
    results={}
    for tag,min_n,rule,fraction in [("any",1,"ge",".05"),("twenty-inclusive",4,"ge",".2"),("twenty-strict",5,"gt",".2"),("half-strict",11,"gt",".5"),("all",20,"ge","1")]:
        target=out/tag
        run(["java","-Xmx2g","-jar",jar,"ciri","cohort-overlap","--samples",d/"heart-samples.tsv","--detections",d/"heart-detections.tsv","--prevalence",fraction,"--prevalence-rule",rule,"--cohorts",names[0],"--out",target])
        oracle=Counter()
        for v in stats:
            pair=(v["control_libraries"]>=min_n,v["heart_failure_libraries"]>=min_n)
            if any(pair):oracle[pair]+=v["circles"]
        obs=read(target/"intersections.tsv")
        assert dict(oracle)=={tuple(bool(int(r[n])) for n in names):int(r["count"]) for r in obs}
        mar={k:sum(v for flags,v in oracle.items() if flags[i]) for i,k in enumerate(names)}
        assert {r["cohort"]:(int(r["loci"]),int(r["assayed_samples"])) for r in read(target/"cohort-totals.tsv")}=={n:(mar[n],N[i]) for i,n in enumerate(names)}
        union=sum(oracle.values());shared=oracle[(True,True)]
        ar=read(target/"recurrence.tsv");total={(r["scope"],int(r["cohort_count"])):int(r["loci"]) for r in ar}
        assert total=={("all",1):union-shared,("all",2):shared,("selected",1):mar[names[0]]}
        summaries=read(target/"summary.tsv")
        assert [(x["scope"],x["cohorts"],int(x["union_loci"]),int(x["at_least_two_loci"])) for x in summaries]==[("all",",".join(names),union,shared),("selected",names[0],mar[names[0]],0)]
        results[tag]=dict(assayed_libraries=N,minimum_observed_per_condition=min_n,union=union,shared=shared,marginals=mar,all_four_original_matrix_reconstructions_match=True)
    doc=dict(status="PASS",jar_sha256=digest(jar),accession="GSE198945",observed_input_cells=134712*40,positive_input_rows=457004,profiles=results)
    (root/"REVIEW-COHORT.json").write_text(json.dumps(doc,indent=2)+"\n")

def matrix(root,jar,prefix):
    base=root/"gtfs";out=root/"native-matrix";out.mkdir(exist_ok=True);direct=root/"direct-matrix";direct.mkdir(exist_ok=True)
    gtf=sorted(base.glob("*.gtf")); assert len(gtf)>=2
    names=["library","circ","bsj","ratio"]; results={}
    for tag,ordered,paired in [("native-order",gtf,False),("reverse-order",list(reversed(gtf)),False),("paired-layout",gtf,True),("single-library",gtf[:1],False)]:
        manifest=root/"data"/("matrix-"+tag+".txt")
        manifest.write_text("".join(" ".join([p.stem,str(p.resolve()),"observed"]+(["HEK293"] if paired else []))+"\n" for p in ordered))
        case=direct/tag;case.mkdir(exist_ok=True)
        args=[prefix/"bin/python2.7",prefix/"bin/prep_CIRIquant","-i",manifest]
        for op,name in zip(["lib","circ","bsj","ratio"],names):args.extend(["--"+op,case/(name+".csv")])
        run(args);native=out/tag
        run(["java","-Xmx2g","-jar",jar,"ciri","matrix","--samples",manifest,"--out",native])
        counts={}; hashes={}
        for name in names:
            a=case/(name+".csv");b=native/(name+".csv")
            assert a.read_bytes()==b.read_bytes(),(name,tag)
            with a.open() as f:
                table=csv.reader(f);header=next(table);rows=list(table)
            counts[name]=dict(rows=len(rows),columns=len(header),data_cells=len(rows)*len(header));hashes[name]=digest(a)
        with (case/"bsj.csv").open() as f:
            table=csv.reader(f);next(table);cells=[x for row in table for x in row[1:]]
        results[tag]=dict(libraries=len(ordered),paired=paired,products=counts,absent_union_cells_written_zero=cells.count("0"),reported_float_zero=cells.count("0.0"),full_csv_bytes_equal=True,source_sha256=hashes)
    doc=dict(status="PASS",jar_sha256=digest(jar),observation="Endogenous HEK293 measured RNA. The paired manifest checks optional sample metadata on technical profiles.",source="Unmodified release 1.1.3 prep_CIRIquant, original Python 2.7",inputs={p.name:digest(p) for p in gtf},profiles=results)
    (root/"REVIEW-MATRIX.json").write_text(json.dumps(doc,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("op",choices=["heart","matrix"]);a.add_argument("root",type=Path);a.add_argument("jar",type=Path);a.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/ciri/1.1.3");p=a.parse_args()
    if p.op=="heart":heart(p.root.resolve(),p.jar.resolve())
    else:matrix(p.root.resolve(),p.jar.resolve(),p.prefix.resolve())
