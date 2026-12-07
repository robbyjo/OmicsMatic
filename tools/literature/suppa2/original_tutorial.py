"""Compare original SUPPA2 against its independently deposited whole-genome human tutorial results."""
import argparse, gzip, hashlib, json, math, os, shutil, subprocess
from pathlib import Path
from original_direct import split

def tables(path):
    with path.open() as f:
        header=next(f).strip().split("\t"); data={}
        for line in f:
            key,*values=line.rstrip().split("\t")
            if key in data:raise ValueError("Duplicate event "+key)
            data[key]=[float(x) if x!="NA" else math.nan for x in values]
        return header,data

def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("--runtime",type=Path,default=Path.home()/".local/opt/omicsmatic/suppa2/2.3");a=ap.parse_args()
    root=a.root.resolve();wd=root/"whole";wd.mkdir(exist_ok=True);i=root/"inputs";ioe=wd/"deposited.ioe"
    with gzip.open(root/"refs/hg19_ensembl_events_all_events.ioe.gz","rb") as src,ioe.open("wb") as dest:shutil.copyfileobj(src,dest)
    env=dict(os.environ,PYTHONHASHSEED="0",OPENBLAS_NUM_THREADS="1")
    def run(name,args):
        with (wd/(name+".log")).open("wb") as log:
            subprocess.run([a.runtime/"bin/python","-B",a.runtime/"suppa.py",*args],cwd=wd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    run("psi",["psiPerEvent","-i",ioe,"-e",i/"iso_tpm_formatted.txt","-o",wd/"events"])
    split(wd/"events.psi",wd/"TRA2_NC_events.psi",wd/"TRA2_KD_events.psi")
    run("empirical",["diffSplice","-m","empirical","-gc","-i",ioe,"-p",wd/"TRA2_KD_events.psi",wd/"TRA2_NC_events.psi","-e",i/"TRA2_KD_iso.tpm",i/"TRA2_NC_iso.tpm","-o",wd/"events"])
    h,actual=tables(wd/"events.dpsi");h2,expected=tables(i/"published.dpsi")
    assert h==h2
    common=actual.keys()&expected.keys()
    col_stats=[]
    for idx in (0,1):
        errors=[]; matched_nan=0;discordant_nan=0
        for k in common:
            a1,a2=actual[k][idx],expected[k][idx]
            if math.isfinite(a1) and math.isfinite(a2): errors.append(abs(a1-a2))
            elif math.isnan(a1) and math.isnan(a2):matched_nan+=1
            else:discordant_nan+=1
        errors.sort()
        col_stats.append(dict(column=h[idx],finite=len(errors),matching_NaN=matched_nan,discordant_NaN=discordant_nan,maximum_error=max(errors),median_error=errors[len(errors)//2],within_1e_8=sum(e<1e-8 for e in errors)))
    key="ENSG00000149554;SE:chr11:125496728-125497502:125497725-125499127:+"
    samples,psi=tables(wd/"events.psi")
    printed=[.7471194793,.7892328982,.781078454,.4554597402,.4493233894,.4237912839]
    differences=[abs(a-b) for a,b in zip(psi[key],printed)];assert len(samples)==6 and max(differences)<1e-8
    out=dict(release="2.3",source="SUPPA_supplementary_data",samples=samples,psi_rows=len(psi),direct_differential_rows=len(actual),deposited_rows=len(expected),common_events=len(common),only_original=len(actual.keys()-expected.keys()),only_deposited=len(expected.keys()-actual.keys()),columns=col_stats,chek1=dict(event=key,printed_psi=printed,direct_psi=psi[key],max_printed_psi_error=max(differences),deposited_delta_and_p=expected[key],direct_delta_and_p=actual[key]))
    (root/"ORIGINAL-TUTORIAL.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()
