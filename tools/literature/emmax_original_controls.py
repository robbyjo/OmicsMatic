"""Generate a deterministic quantitative-trait fixture and qualify two original EMMAX releases."""
import argparse
import json
from pathlib import Path
import random
import subprocess
from emmax_original_setup import RELEASES, sha


def write_rows(path, rows):
    with path.open("w",encoding="utf8",newline="\n") as f:
        for row in rows:
            f.write("\t".join(map(str,row))+"\n")


def fixture(folder):
    folder.mkdir(parents=True,exist_ok=False)
    randomizer=random.Random(7619235)
    ids=[("F%02d"%(i//2),"I%02d"%i) for i in range(32)]
    write_rows(folder/"reference.tfam",[(*pair,0,0,(i%2)+1,-9) for i,pair in enumerate(ids)])
    loci=[]
    dosages=[]
    for marker in range(96):
        freq=0.08+0.84*randomizer.random()
        calls=[(1+int(randomizer.random()<freq),1+int(randomizer.random()<freq)) for sample in ids]
        if marker%11==0:
            calls[marker%32]=(0,0)
        if marker==95:
            calls=[(1,1)]*32
        loci.append([1+marker%2,f"mark{marker+1:03}",0,100000+marker,*[a for pair in calls for a in pair]])
        dosages.append([a+b-2 if a>0 else 0 for a,b in calls])
    write_rows(folder/"reference.tped",loci)
    trait=[2+0.42*dosages[5][i]+0.15*dosages[6][i]-0.1*i+randomizer.gauss(0,0.7) for i in range(32)]
    write_rows(folder/"phenotype.txt",[(*pair,round(trait[i],9)) for i,pair in enumerate(ids)])
    write_rows(folder/"phenotype-missing.txt",[(*pair,"NA" if i in (2,10,16) else round(trait[i],9)) for i,pair in enumerate(ids)])
    write_rows(folder/"covariates.txt",[(*pair,1,i%2,round((i-12)/18.0,9)) for i,pair in enumerate(ids)])
    (folder/"quantitative.tfam").write_bytes((folder/"reference.tfam").read_bytes())
    values=[round(((i*7)%23-12)*0.73+(i%3)*0.137,4) for i in range(32)]
    values[0]=0
    qrows=[]
    for idx,(name,vals) in enumerate([
            ("signed",values),("twice",[2*x for x in values]),
            ("absent-NA",["NA",*values[1:]]),("absent-N",["N",*values[1:]]),
            ("absent-question",["?",*values[1:]])]):
        qrows.append([1,name,0,501+idx,*vals])
    write_rows(folder/"quantitative.tped",qrows)


def compare(runtime, out, jar):
    fixture(out)
    report={"samples":32,"markers":96,"whole_missing_genotypes":9,"monomorphic_markers":1,
            "fixture_sha256":{p.name:sha(p.read_bytes()) for p in sorted(out.iterdir())},"profiles":{}}
    if jar:report["jar_sha256"]=sha(jar.read_bytes())
    def invoke(argv, cwd, label, status=0):
        cp=subprocess.run([str(arg) for arg in argv],cwd=cwd,capture_output=True,timeout=120)
        (cwd/(label+".console")).write_bytes(cp.stdout+cp.stderr)
        if cp.returncode!=status:
            raise ValueError(f"{label} exit {cp.returncode}; inspect its console")
    for v,(_,_,binaries) in RELEASES.items():
        kinexe=runtime/v/"emmax-kin"
        assoc=runtime/v/"emmax"
        for name,(_,expected) in binaries.items():
            if sha((runtime/v/name).read_bytes())!=expected:raise ValueError("Restore the verified "+v+" binary "+name)
        for mode in ("bn","ibs"):
            work=out/(v+"-"+mode);work.mkdir()
            for ext in (".tped",".tfam"):(work/("in"+ext)).symlink_to(out/("reference"+ext))
            invoke([kinexe,"-d","10",*(["-s"] if mode=="ibs" else []),"in"],work,"kin")
            matrix,=work.glob("*.kinf")
            matrows=[row.split() for row in matrix.read_text().splitlines()]
            if len(matrows)!=32 or any(len(row)!=32 for row in matrows):raise ValueError("Wrong original matrix dimensions")
            case={"matrix_sha256":sha(matrix.read_bytes()),"matrix_cells":32*32,"association":{}}
            if jar:
                dest=work/"packaged-kin"
                invoke(["java","-jar",jar,"emmax","kin-original","--input",out/"reference","--runtime-version",v,
                        "--executable",kinexe,"--method",mode,"--digits","10","--out",dest,"--no-log","--no-config"],work,"wrapped-kin")
                assert (dest/"kinship.kinf").read_bytes()==matrix.read_bytes()
            for label,pheno,adjust in [("plain","phenotype.txt",False),("adjusted","phenotype.txt",True),("missing","phenotype-missing.txt",False)]:
                ph=out/pheno
                invoke([assoc,"-d","10","-t","in","-p",ph,"-k",matrix,*(["-c",out/"covariates.txt"] if adjust else []),"-o",label],work,label)
                scores=work/(label+".ps");reml=work/(label+".reml")
                rows=[line.split() for line in scores.read_text().splitlines()]
                expected_columns=3 if v=="beta-07Mar2010" else 4
                assert len(rows)==96 and all(len(row)==expected_columns for row in rows)
                assert rows[-1][0]=="mark096" and float(rows[-1][-1])==1
                assert len(reml.read_text().splitlines())==6
                case["association"][label]={"marker_rows":96,"phenotyped":29 if label=="missing" else 32,
                    "columns":expected_columns,"ps_sha256":sha(scores.read_bytes()),"reml_sha256":sha(reml.read_bytes()),
                    "monomorphic_original_fields":rows[-1][1:]}
                if jar:
                    dest=work/("packaged-"+label)
                    invoke(["java","-jar",jar,"emmax","assoc-original","--input",out/"reference","--pheno",ph,
                            "--kinship",matrix,"--runtime-version",v,"--executable",assoc,"--digits","10",
                            *(["--covariates",out/"covariates.txt"] if adjust else []),"--out",dest,"--no-log","--no-config"],work,"wrapped-"+label)
                    assert (dest/"result.ps").read_bytes()==scores.read_bytes() and (dest/"result.reml").read_bytes()==reml.read_bytes()
                    if any("nan" in field.lower() for field in rows[-1][1:]):
                        assert "nonfinite" in (dest/"WARNINGS.md").read_text()
            invoke([assoc,"-Z","-d","10","-t",out/"quantitative","-p",out/"phenotype.txt","-k",matrix,
                    "-o","quantitative"],work,"quantitative")
            score=work/"quantitative.ps";reml=work/"quantitative.reml"
            qrows=[row.split() for row in score.read_text().splitlines()]
            assert [row[0] for row in qrows]==["signed","twice","absent-NA","absent-N","absent-question"]
            assert qrows[2][1:]==qrows[3][1:]==qrows[4][1:]
            assert abs(float(qrows[0][1])-2*float(qrows[1][1]))<1e-8
            assert abs(float(qrows[0][-1])-float(qrows[1][-1]))<1e-8
            assert qrows[0][1:]!=qrows[2][1:]
            case["quantitative"]={"rows":5,"ps_sha256":sha(score.read_bytes()),"reml_sha256":sha(reml.read_bytes()),
                                 "zero_and_missing_distinguished":True,"missing_tokens_equivalent":["NA","N","?"],
                                 "doubling_predictor_halves_beta_and_preserves_p":True}
            if jar:
                dest=work/"packaged-quantitative"
                invoke(["java","-jar",jar,"emmax","assoc-original","--input",out/"quantitative","--predictor-format","quantitative",
                        "--pheno",out/"phenotype.txt","--kinship",matrix,"--executable",assoc,"--digits","10",
                        "--runtime-version",v,"--out",dest,"--no-log","--no-config"],work,"wrapped-quantitative")
                assert (dest/"result.ps").read_bytes()==score.read_bytes() and (dest/"result.reml").read_bytes()==reml.read_bytes()
            report["profiles"][v+"-"+mode]=case
    if jar:
        v="beta-07Mar2010";exe=runtime/v/"emmax-kin"
        flags=["--runtime-version",v,"--input",out/"reference"]
        for key,options,code in [("missing","--executable",3),("wrong-release","--executable",3),("bad-method","--method",2)]:
            dest=out/("negative-"+key)
            if key=="missing":more=[options,out/"missing-executable"]
            elif key=="wrong-release":more=[options,runtime/"2012-02-10"/"emmax-kin"]
            else:more=["--executable",exe,options,"unrecognized"]
            invoke(["java","-jar",jar,"emmax","kin-original",*flags,*more,"--out",dest,"--no-log","--no-config"],out,key,code)
            assert (dest/"WARNINGS.md").is_file() and not (dest/"kinship.kinf").exists()
        report["negative_control_exits"]={"missing":3,"wrong-release":3,"bad-method":2}
    (out/"original-controls.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--runtime",required=True,type=Path)
    cli.add_argument("--out",required=True,type=Path)
    cli.add_argument("--jar",type=Path)
    a=cli.parse_args()
    compare(a.runtime.resolve(),a.out.resolve(),a.jar.resolve() if a.jar else None)
