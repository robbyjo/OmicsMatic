"""Compare every upstream file with its packaged counterpart, including original failure diagnostics."""
import argparse, concurrent.futures, hashlib, json, math, os, subprocess
from pathlib import Path
from original_direct import SRC
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("--output",default="package");a=p.parse_args();r=a.root.resolve();i=r/"inputs";jar=a.jar.resolve()
    out=r/a.output;out.mkdir(exist_ok=True)
    direct=json.loads((r/"ORIGINAL-DIRECT.json").read_text())["runs"]
    def compare(case):
        v,k=case["version"],case["mode"];d=r/"direct"/v;actual=out/v/k
        psi=d/"TRA2_KD_events.psi";nc=d/"TRA2_NC_events.psi";tpm=i/"TRA2_KD_iso.tpm";tnc=i/"TRA2_NC_iso.tpm"
        if k in ["strict","variable","isoforms"]:
            op="original-events";opts=["--gtf",i/"chr11.gtf"]
            opts+=["--format","ioi","--pool-genes","true"] if k=="isoforms" else ["--boundary","S" if k=="strict" else "V"]
        elif k in ["psi","filtered"]:
            op="original-psi";opts=["--ioe",i/"chr11.ioe","--expression",r/"refs/iso_tpm_formatted.txt.gz","--save-tpm","true","--total-filter","5" if k=="filtered" else "0"]
        elif k=="isoform-psi":
            op="original-isoform";opts=["--gtf",i/"chr11.gtf","--expression",i/"iso_tpm_formatted.txt"]
        elif k in ["empirical","classical"]:
            op="original-diff";opts=["--ioe",i/"chr11.ioe","--psi",str(psi)+","+str(nc),"--tpm",str(tpm)+","+str(tnc),"--method",k,"--gene-correction","true"]
        else:
            op="original-cluster";ref="Busskamp.chr11." if k=="optics" else "Busskamp_multicondition.SE."
            opts=["--dpsi",i/(ref+"dpsi"),"--psivec",i/(ref+"psivec"),"--groups","1-3,4-6,7-9,10-12","--eps","0.2"]
            opts+=(["--clustering","OPTICS","--separation","0.1","--min-pts","5"] if k=="optics" else ["--min-pts","20"])
        cmd=["java","-jar",str(jar),"suppa2",op,*map(str,opts),"--release",v,"--out",str(actual)]
        proc=subprocess.run(cmd,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),capture_output=True,text=True)
        if "expected_original_exit" in case:
            assert proc.returncode==2 and (actual/"diagnostics/external.log").is_file() and not (actual/"original").exists()
            assert "nan_th" in (actual/"diagnostics/external.log").read_text()
            return dict(release=v,mode=k,status="matching upstream failure",packaged_code=2)
        if proc.returncode:raise RuntimeError((v,k,proc.returncode,proc.stderr[-650:]))
        compared={}
        for name,meta in case["products"].items():
            orig=d/k/name;pack=actual/"original"/name
            assert sha(orig)==sha(pack),(v,k,name)
            compared[name]=dict(bytes=meta["bytes"],lines=meta["lines"],sha256=sha(orig))
        assert set(compared)=={f.name for f in (actual/"original").glob("events*")}
        return dict(release=v,mode=k,status="PASS",compared=compared)
    with concurrent.futures.ThreadPoolExecutor(3) as ex:rows=list(ex.map(compare,direct))
    output=dict(status="PASS",jar_sha256=sha(jar),attempts=len(rows),reportable=sum(k["status"]=="PASS" for k in rows),byte_identical_files=sum(len(k.get("compared",{})) for k in rows),bytes=sum(t["bytes"] for k in rows for t in k.get("compared",{}).values()),runs=rows)
    (r/"ORIGINAL-COMPARISON.json").write_text(json.dumps(output,indent=2)+"\n")
if __name__=="__main__":main()
