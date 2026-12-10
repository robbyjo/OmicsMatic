#!/usr/bin/env python3
"""Check the public application against complete direct 0.9.1 outputs on measured case-control data."""
import argparse,csv,hashlib,json,math,subprocess
from pathlib import Path

def table(path):
    with path.open(newline="") as f: return list(csv.DictReader(f,delimiter="\t"))

def compare(actual, reference, numeric):
    a,b=table(actual),table(reference)
    assert len(a)==len(b) and a and list(a[0])==list(b[0]), (actual,len(a),len(b))
    worst=0.
    for x,y in zip(a,b):
        for k in y:
            if k not in numeric or y[k]=="NA":
                assert x[k]==y[k],(actual,k,x[k],y[k])
            else:
                u,v=float(x[k]),float(y[k]); assert math.isclose(u,v,rel_tol=2e-10,abs_tol=1e-11),(actual,k,u,v)
                worst=max(worst,abs(u-v))
    return {"rows":len(a),"max_abs_difference":worst}

def verify(a):
    jar,ref,lib=a.jar.resolve(),a.reference.resolve(),a.library.resolve()
    with jar.open("rb") as stream: checksum=hashlib.file_digest(stream,"sha256").hexdigest()
    assert checksum==a.jar_sha256
    dest=a.out.resolve();dest.mkdir()
    def run(name,args,code=0):
        out=dest/name; cmd=["java","-jar",jar,"kernelshap","explain-original","--rscript",a.rscript,"--r-library",lib,*args,"--out",out]
        result=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=900)
        log=result.stdout+result.stderr;(dest/(name+".log")).write_text(log)
        assert result.returncode==code,(name,result.returncode,log[-1800:])
        return out
    data,bg=ref/"data.tsv",ref/"background.tsv"
    def inputs(x,b):return ["--data",x,"--background",b,"--weights",ref/"weights.tsv","--seed",15]
    cv=["--model-rds",ref/"cvglmnet.rds"]
    coef=["--model",ref/"coef.tsv"]
    controls=[
      ("cv-exact-link","exact-link",cv+["--method","exact"]),
      ("cv-exact-risk","exact-risk",cv+["--method","exact","--predict-type","response","--lambda","lambda.min"]),
      ("cv-one-se","one-se",cv+["--method","exact","--predict-type","link","--lambda","lambda.1se"]),
      ("coef-exact-link","exact-link",coef+["--method","exact","--link","identity"]),
      ("coef-exact-risk","exact-risk",coef+["--method","exact","--link","logit"]),
      ("cv-hybrid","hybrid-risk",cv+["--predict-type","response","--method","hybrid","--hybrid-degree",1,"--m",32,"--max-iter",20,"--tol",.02]),
      ("cv-sampling","sampling",cv+["--predict-type","response","--method","sampling","--m",160,"--max-iter",6,"--tol",.02]),
      ("cv-auto","auto-link",cv+["--method","auto"]),
      ("limited-iterations","nonconverged",cv+["--predict-type","response","--method","hybrid","--hybrid-degree",1,"--m",28,"--max-iter",2,"--tol",1e-15]),
      ("univariate-multioutput","one-feature",["--model",ref/"one-feature.coef.tsv","--method","exact","--link","logit"]),
      ("standard-glm","standard-glm",["--model-rds",ref/"glm.rds","--predict-type","response","--method","exact"])]
    proof={"status":"PASS","jar_sha256":checksum,"runtime":{v["key"]:v["value"] for v in table(ref/"panel.tsv")},"cases":{},"negative":{}}
    for name,source,opts in controls:
        d,b=data,bg
        if source in ("one-feature","standard-glm"): d,b=ref/(source+".data.tsv"),ref/(source+".bg.tsv")
        path=run(name,inputs(d,b)+opts)
        info={v["key"]:v["value"] for v in table(path/"settings.tsv")}
        item={"original":source,"exact":info["exact"],"nonconverged_rows":int(info["nonconverged_rows"]),"lambda":info["lambda"],
              "predict_type":info["predict_type"],"prop_exact":float(info["prop_exact"])}
        for t,cols in (("shap",{"shap","se"}),("predictions",{"prediction","baseline"}),("diagnostics",set())):
            item[t]=compare(path/(t+".tsv"),ref/source/(t+".tsv"),cols)
        phis=table(path/"shap.tsv"); predictions=table(path/"predictions.tsv")
        errors=[]
        for row in predictions:
            total=sum(float(v["shap"]) for v in phis if (v["sample"],v["output"])==(row["sample"],row["output"]))
            errors.append(abs(total+float(row["baseline"])-float(row["prediction"])))
        item["efficiency_max_abs_error"]=max(errors);assert max(errors)<1e-8
        if name=="limited-iterations":assert item["nonconverged_rows"]>0 and "max-iter" in (path/"WARNINGS.md").read_text()
        proof["cases"][name]=item
    scores=table(dest/"cv-exact-link/predictions.tsv")
    assert abs(float(scores[0]["baseline"])-float(table(dest/"cv-exact-risk/predictions.tsv")[0]["baseline"]))>.01
    assert any(float(x["prediction"])!=float(y["prediction"]) for x,y in zip(scores,table(dest/"cv-one-se/predictions.tsv")))
    swapped=dest/"reordered-bg.tsv";r=table(bg);keys=list(r[0]);cols=keys[:1]+keys[:0:-1]
    with swapped.open("w",newline="") as f:
        wr=csv.DictWriter(f,cols,delimiter="\t",lineterminator="\n");wr.writeheader();wr.writerows(r)
    path=run("reordered",inputs(data,swapped)+cv+["--method","exact"])
    proof["reordered_features"]=compare(path/"shap.tsv",ref/"exact-link/shap.tsv",{"shap","se"})
    bad=dest/"bad.tsv";bad.write_text("sample\tweight\nabsent\t1\n")
    p=run("wrong-weights",["--data",data,"--background",bg,"--weights",bad,*coef],2)
    assert "Weights require" in (p/"WARNINGS.md").read_text()
    proof["negative"]["wrong_weight_ids"]=2
    p=run("missing-package",["--data",data,"--background",bg,*cv,"--model-package","OmicsMaticAbsentPkg"],3)
    assert "Install" in (p/"WARNINGS.md").read_text() and not (p/"shap.tsv").exists()
    proof["negative"]["missing_model_package"]=3
    p=run("singular-design",["--data",ref/"singular.data.tsv","--background",ref/"singular.bg.tsv",
          "--model",ref/"singular.coef.tsv","--link","logit","--method","sampling","--m",12,"--max-iter",2,"--seed",42],2)
    assert "singular" in (p/"original.log").read_text().lower() and not (p/"shap.tsv").exists()
    proof["negative"]["singular_sampled_design"]={"cli_exit":2,"direct":(ref/"singular-error.txt").read_text().strip()}
    (dest/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(proof,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","reference","library","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--rscript",required=True);p.add_argument("--jar-sha256",required=True)
    verify(p.parse_args())
