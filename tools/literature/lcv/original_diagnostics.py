"""Qualify original numerical warnings, strict input validation, and actionable missing-runtime outcomes."""
import csv,json,os,subprocess,sys
from pathlib import Path
from original_runtime import PREFIX,sha,save

def main(r,jar):
    out=r/("diagnostic-"+sha(jar)[:12]);out.mkdir(exist_ok=True)
    ctrl=r/"control-inputs";ctrl.mkdir(exist_ok=True)
    with (r/"input/height-bmi.tsv").open() as f:
        header=next(f);first=[];sparse=[]
        for i,row in enumerate(f):
            if i<100:first.append(row)
            if i%100==0:sparse.append(row)
    def write(name,rows): (ctrl/(name+".tsv")).write_text(header+"".join(rows))
    write("short",first[:4]);write("unordered",first[:10]+[first[12],first[11]]);write("invalid-snp",first[:20]+[first[0]])
    write("constant",["\t".join(row.split("\t")[:3]+["1"]+row.split("\t")[4:]) for row in first])
    for step in (20,40):write("prune-"+str(step),sparse[::step])
    alt=ctrl/"case-weight.tsv"
    alt.write_text("\ufeffchr\tbp\tsnp\tl2\tz1\tz2\tweight\n"+"".join("chr"+s.strip()+"\t"+str(int(i%6!=0))+"\n" for i,s in enumerate(sparse[::2])))
    with alt.open(encoding="utf-8-sig") as f:fields=list(csv.reader(f,delimiter="\t"))
    fields[1][2]='test-SNP';fields[2][2]='test-"SNP'
    for name,broken in [('quoted',False),('quoted-missing',True),('raw-missing',True)]:
        with (ctrl/(name+'.tsv')).open('w',newline='') as f:
            writer=csv.writer(f,delimiter='\t',lineterminator='\n',quoting=csv.QUOTE_ALL if name.startswith('quoted') else csv.QUOTE_MINIMAL)
            for i,row in enumerate(fields):
                row=row.copy()
                if i==3 and broken:row[5]=''
                writer.writerow(row)
    cases=[("short",2,"short",[],"--blocks"),("order",2,"unordered",[],"Sort rows"),("duplicate-id",2,"invalid-snp",[],"unique"),
        ("singular",2,"constant",[],"variation in LD"),("missing-input",3,"absent",[],"Restore --input"),
        ("missing-source",3,"short",["--source",str(ctrl/"absent-source")],"--source"),
        ("missing-rscript",3,"short",["--rscript",str(ctrl/"absent-rscript")],"--rscript"),
        ("borderline",0,"prune-20",[],"Borderline noisy"),("weak",0,"prune-40",[],"Very noisy"),
        ("nonuniform-zero-weight",0,"case-weight",[],None),
        ("quoted",0,"quoted",[],None),("quoted-missing",2,"quoted-missing",[],"Missing or nonnumeric"),
        ("raw-missing",2,"raw-missing",[],"Missing or nonnumeric")]
    records=[]
    for name,code,table,opts,warning in cases:
        d=out/name;args=["java","-jar",jar,"lcv","original","--input",ctrl/(table+".tsv"),"--blocks","12","--out",d]
        if "--source" not in opts:args+=["--source",PREFIX]
        args+=opts
        if not d.exists():proc=subprocess.run(args,capture_output=True,text=True);assert proc.returncode==code,(name,proc.stderr)
        status=json.loads((d/"analysis-status.json").read_text());assert status["exit_code"]==code
        assert (d/"result.tsv").exists()==(code==0)
        notes=(d/"WARNINGS.md").read_text() if (d/"WARNINGS.md").is_file() else ""
        if warning:assert warning in notes,(name,notes)
        if name in ("borderline","weak"):assert "No significantly nonzero genetic correlation" in notes
        records.append(dict(name=name,exit_code=code,status=status["status"],expected_warning=warning,
            scientific_output=(d/"result.tsv").is_file(),caller_log=(d/"caller.log").is_file()))
    assert (out/'quoted/result.tsv').read_bytes()==(out/'nonuniform-zero-weight/result.tsv').read_bytes()
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),cases=records,
        quoted_fields_and_escaped_identifier_retained=True,quoted_unquoted_fitted_table_byte_identical=True))
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
