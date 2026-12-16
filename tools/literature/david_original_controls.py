"""Compare both original saved-report readers against historical DAVID server outputs and direct S4 imports."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

HEAD = ["Category", "Term", "Count", "%", "PValue", "Genes", "List Total", "Pop Hits",
        "Pop Total", "Fold Enrichment", "Bonferroni", "Benjamini", "FDR"]
TEXT = {0, 1, 5}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(file):
    with file.open(encoding="utf-8", newline="") as reader:
        return list(csv.reader(reader, delimiter="\t", quoting=csv.QUOTE_NONE))

def source_cluster(path):
    starts, values = [], []
    label = None
    for row in rows(path):
        if not row or row == HEAD:
            continue
        if row[0].startswith("Annotation Cluster "):
            label = int(row[0].split()[-1])
            starts.append([str(label), row[1].split(": ")[1], "0"])
        else:
            assert len(row) == len(HEAD) and label is not None
            starts[-1][2] = str(int(starts[-1][2]) + 1)
            values.append([str(label)] + row)
    return starts, values

def compare(expected, actual, text_columns):
    assert len(expected)==len(actual), (len(expected),len(actual))
    cells, maximum_relative = 0, 0
    for i, (ex, got) in enumerate(zip(expected,actual), start=1):
        assert len(ex)==len(got)
        for j,(x,y) in enumerate(zip(ex,got)):
            cells+=1
            if j in text_columns or x in ("NA","NaN"):
                assert x==y,(i,j,x,y)
            else:
                a,b=float(x),float(y)
                assert math.isfinite(a) and math.isfinite(b)
                rel=abs(a-b)/max(abs(a),1e-300)
                assert rel<4e-12,(i,j,x,y,rel)
                maximum_relative=max(maximum_relative,rel)
    return {"rows":len(expected),"fields":cells,"maximum_relative_error":maximum_relative}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ("jar","rscript","references","out","receipt"):
        parser.add_argument("--"+field,required=True,type=Path)
    parser.add_argument("--r-library",default="")
    parser.add_argument("--newer-rscript",type=Path)
    parser.add_argument("--newer-r-library",type=Path)
    args=parser.parse_args()
    root=args.out.resolve()
    root.mkdir(parents=True,exist_ok=False)
    direct_script=Path(__file__).with_name("david_original_reference.R").resolve()
    jar=args.jar.resolve()
    runs=[]
    def run(op,report,dest,code=0,extra=None):
        cmd=["java","-jar",str(jar),"david","read-"+op+"-original","--input",str(report),
             "--out",str(dest),"--rscript",str(args.rscript)]
        if args.r_library: cmd+=["--r-library",args.r_library]
        cmd+=(extra or [])+["--no-log","--no-config"]
        p=subprocess.run(cmd,capture_output=True,text=True)
        if p.returncode!=code:
            raise RuntimeError(f"{op} expected {code}, observed {p.returncode}: {p.stderr[-1200:]}")
        return json.loads((dest/"analysis-status.json").read_text())["status"]

    for i in (1,2):
        for op,basename in (("chart","functionalAnnotationChartReport"),("clusters","termClusterReport")):
            src=(args.references/(basename+str(i)+".tab")).resolve()
            dest=root/(op+str(i))
            direct=root/("direct-"+dest.name)
            direct.mkdir()
            subprocess.run([str(args.rscript),"--vanilla",str(direct_script),op,str(src),
                            str(direct),args.r_library],check=True)
            assert run(op,src,dest)=="completed"
            products={}
            if op=="chart":
                expected=rows(src)
                packaged=rows(dest/"chart.tsv")
                direct_rows=rows(direct/"chart.tsv")
                assert expected[0]==packaged[0]==HEAD
                products["chart"]=compare(expected[1:],packaged[1:],TEXT)
                assert direct_rows[1:]==packaged[1:]
            else:
                blocks,members=source_cluster(src)
                groups=rows(dest/"clusters.tsv"); flat=rows(dest/"clustermembers.tsv")
                assert groups[0]==["cluster_index","enrichment_score","terms"] and flat[0]==["cluster_index"]+HEAD
                products["clusters"]=compare(blocks,groups[1:],{0,2})
                products["members"]=compare(members,flat[1:],{0,1,2,6})
                assert rows(direct/"clustermembers.tsv")[1:]==flat[1:]
                assert rows(direct/"clusters.tsv")[1:]==[r[1:] for r in groups[1:]]
            runs.append({"operation":op,"reference":src.name,"source_sha256":digest(src),
                         "direct_s4_values_match_packaged":True,"products":products})
    controls={}
    for name,op,contents,expected,flag in (
        ("empty-chart","chart","\t".join(HEAD)+"\n",0,"completed-with-warnings"),
        ("empty-clusters","clusters","",0,"completed-with-warnings"),
        ("bad-chart","chart","Term\tPValue\nx\t0.5\n",2,"failed"),
        ("bad-clusters","clusters","Annotation Cluster 1\tEnrichment Score: 2.4\nwrong\n\n",2,"failed"),
        ("missing-chart","chart",None,3,"skipped")):
        src=root/(name+".txt")
        if contents is not None: src.write_text(contents)
        result=run(op,src,root/name,expected)
        assert result==flag
        controls[name]={"exit_code":expected,"status":result}
    src=args.references/"termClusterReport1.tab"
    trim=root/"newline-terminal.txt";trim.write_bytes(src.read_bytes().rstrip(b"\r\n")+b"\n")
    dest=root/"end-separator"
    assert run("clusters",trim,dest)=="completed-with-warnings"
    assert (dest/"clustermembers.tsv").read_bytes()==(root/"clusters1/clustermembers.tsv").read_bytes()
    controls["restored_terminal_separator"]={"exit_code":0,"status":"completed-with-warnings","all_members_unchanged":True}
    bad_value=root/"original-coercion.txt"
    exemplar=rows(args.references/"functionalAnnotationChartReport1.tab")[1]
    exemplar[4]="unparseable"
    bad_value.write_text("\t".join(HEAD)+"\n"+"\t".join(exemplar)+"\n")
    dest=root/"original-coercion"
    assert run("chart",bad_value,dest)=="completed-with-warnings"
    assert rows(dest/"chart.tsv")[1][4]=="NA" and "Original R reader:" in (dest/"WARNINGS.md").read_text()
    controls["original_numeric_coercion"]={"exit_code":0,"status":"completed-with-warnings","PValue":"NA"}
    if args.newer_rscript:
        dest=root/"newer-r-clusters"
        cmd=["java","-jar",str(jar),"david","read-clusters-original","--input",str(src),"--out",str(dest),
             "--rscript",str(args.newer_rscript),"--no-log","--no-config"]
        if args.newer_r_library: cmd+=["--r-library",str(args.newer_r_library)]
        result=subprocess.run(cmd,capture_output=True,text=True)
        assert result.returncode==3 and "R 4.0.x" in (dest/"WARNINGS.md").read_text()
        assert not (dest/"clustermembers.tsv").exists()
        controls["incompatible_r_cluster_reader"]={"exit_code":3,"status":"skipped"}
    result={"schema":1,"scope":"Local original RDAVIDWebService 1.28.0 readers of previously computed DAVID reports",
            "jar_sha256":digest(jar),"direct_script_sha256":digest(direct_script),"control_script_sha256":digest(Path(__file__)),
            "online_gene_submissions":0,"runtime":rows(root/"chart1/runtime.tsv")[1][:2],
            "reports":runs,"diagnostics":controls}
    args.receipt.write_text(json.dumps(result,indent=2)+"\n")
    print("qualified",len(runs),"original reports and",len(controls),"diagnostics")

if __name__=="__main__":
    main()
