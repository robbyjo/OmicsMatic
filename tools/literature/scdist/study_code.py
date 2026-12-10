"""Check the entire authors' source archive for P046 statistical callers and exported artifacts."""
import argparse,hashlib,io,json,re,tarfile
from pathlib import Path
from urllib.request import urlopen

COMMIT="353b9a93ec420b20c7cf2e2f3949e36759a3af04"
REPO="enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts"
URL="https://codeload.github.com/"+REPO+"/tar.gz/"+COMMIT
SHA="4a8b0300c712e75f390c6729b45f62784b004c2be22756a4c2c60297d4001de3"

def audit():
    with urlopen(URL,timeout=60) as resp:b=resp.read()
    assert hashlib.sha256(b).hexdigest()==SHA and len(b)==308500
    code={};paths=[];n=0
    with tarfile.open(fileobj=io.BytesIO(b)) as z:
        for member in z.getmembers():
            if not member.isfile():continue
            p=member.name.split("/",1)[1];paths.append(p)
            if not re.search(r"[.](r|py|sh|ipynb|rmd)$",p,re.I):continue
            n+=1;data=z.extractfile(member).read();lines=data.decode(errors="replace").splitlines()
            calls=[i for i,l in enumerate(lines,1) if re.search(r"featureImportance|distGenes\s*\(|\$beta\.hat|scDist\s*\(",l,re.I)]
            if calls:
                code[p]=dict(sha256=hashlib.sha256(data).hexdigest(),relevant_lines=calls,
                    fitted_scDist=[i for i,l in enumerate(lines,1) if "out <- scDist(" in l],
                    distGenes_calls=[i for i,l in enumerate(lines,1) if "p2 <- distGenes(" in l],
                    featureImportance_calls=[i for i,l in enumerate(lines,1) if "featureImportance(" in l],
                    extracted_sct_data_layer=any('assay = "SCT", layer = "data"' in l for l in lines),
                    condition_and_batch=any('fixed.effects = c("Condition","Batch")' in l for l in lines),
                    random_orig_ident=any('random.effects="orig.ident"' in l for l in lines),
                    cluster_class=any('clusters="class"' in l for l in lines),
                    explicit_seed=any("set.seed(" in l for l in lines))
    assert n==185 and len(paths)==259 and len(code)==2 and sum(len(s["distGenes_calls"]) for s in code.values())==6
    original_names=["Class_Removed_Low_Features_and_Outliers_Merged_dbl_filt_class.Rds","Regressed_Ctrl_sh4_scDist_V2.rds","Test_Regressed_Ctrl_sh7_scDist_V2.rds","sh4_scDIST.csv","sh7_scDIST.csv"]
    return dict(status="PASS",source=URL,commit=COMMIT,archive_sha256=SHA,archive_bytes=len(b),all_files=len(paths),code_files=n,
           matches=code,original_named_artifacts_present=[p for p in paths if Path(p).name in original_names],
           design="Split each condition against Ctrl, derive Batch from last orig.ident character, use SCTransform vars.to.regress=percent.mt and SCT/data, fit Condition then Batch with random orig.ident per class. The sh7 script explicitly coerces all four variables to factors.",
           feature_plot="Six calls to 1.1.5 distGenes(out, cluster=...) rank signed beta.hat and label five per signed tail by default. Extended Data 5c's caption mentions three highlighted genes. PDF page 20 shows twelve expression UMAP panels. The public scripts do not establish how the plotted genes were selected from those signed vectors. Three labels per tail is our sensitivity. The submitted code contains no call to featureImportance().")
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--out",required=True,type=Path);a=cli.parse_args()
    result=audit()
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
