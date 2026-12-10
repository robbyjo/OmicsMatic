"""Run the packaged original on each mouse panel, preserving failures and diagnostic single-foreground reruns."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from study_original import PEAKS

TYPES = ("Peak2Peak", "Peak2NonPeak", "Peak2ALL", "ALL2ALL")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("jar","panel","out","source","bin-dir","r-library"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--resume",action="store_true",help="Reuse completed products or captured source failure logs in this same output.")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=a.resume)
    def file_hash(path):
        with path.open("rb") as stream:
            return hashlib.file_digest(stream,"sha256").hexdigest()
    inputs=[a.panel/c/f for c in ("MEF","mESC") for f in ("source.mcool","chrom.sizes")]
    inputs.extend(a.panel/"peaks"/f for f in PEAKS.values())
    identity={"jar":file_hash(a.jar),"inputs":{str(f.relative_to(a.panel)):file_hash(f) for f in inputs},
              "source_dir":str(a.source.resolve()),"bin_dir":str(a.bin_dir.resolve()),
              "r_library":str(a.r_library.resolve())}
    pin=a.out/"run-identity.json"
    if a.resume:
        if not pin.is_file() or json.loads(pin.read_text())!=identity:
            raise ValueError("Resume requires the same pinned JAR, panel inputs and source/runtime paths. Use a new directory.")
    else:
        pin.write_text(json.dumps(identity,indent=2)+"\n")
    def execute(condition,peak,interaction):
        label=condition+"-"+peak
        name=label if interaction==5 else label+"--"+TYPES[interaction-1]
        folder=a.panel/condition
        dest=a.out/name
        log=a.out/(name+".log")
        cmd=["java","-Xmx1500m","-jar",a.jar.resolve(),"fit-hichip","call-original",
             "--map",folder/"source.mcool","--peaks",a.panel/"peaks"/PEAKS[peak],
             "--chrom-sizes",folder/"chrom.sizes","--out",dest,
             "--release","publication-era","--source-dir",a.source,"--bin-dir",a.bin_dir,
             "--r-library",a.r_library,"--resolution","1000","--min-distance","1000",
             "--max-distance","2000000","--interaction-type",str(interaction),"--background","loose",
             "--fdr","0.01","--merge","1","--timeout-seconds","3600"]
        products=dest/"products.tsv"
        def known_fail():
            return log.is_file() and "FAIL2" in log.read_text(errors="replace") and "smooth.spline" in log.read_text(errors="replace")
        if not (a.resume and (products.is_file() or known_fail())):
            if dest.exists(): raise ValueError("Unverified previous output "+str(dest))
            with log.open("w") as stream:
                rc=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT).returncode
            if rc and not known_fail():
                raise RuntimeError("Unexpected original failure, inspect "+str(log))
        if not products.is_file():
            if not known_fail() or not (dest/"WARNINGS.md").is_file() or any(dest.glob("*/all.tsv")) or any(dest.glob("*/merged.tsv")):
                raise RuntimeError("Expected atomic FAIL2 with no product for "+name)
            return {"run":name,"status":"FAIL2","reason":"original smooth.spline failed; partial products withheld"}
        with products.open() as stream:
            cases=list(csv.DictReader(stream,delimiter="\t"))
        expected=TYPES if interaction==5 else (TYPES[interaction-1],)
        if {r["foreground"] for r in cases}!=set(expected) or len(cases)!=len(expected):
            raise RuntimeError("Incomplete packaged products "+str(dest))
        return {"run":name,"status":"PASS","foregrounds":list(expected)}
    combos=[(c,k) for k in PEAKS for c in ("MEF","mESC")]
    with ThreadPoolExecutor(a.workers) as pool:
        rows=list(pool.map(lambda task:execute(*task,5),combos))
        # Refit all four separately only when the requested four-class model failed.
        singles=[(c,k,t) for (c,k),r in zip(combos,rows) if r["status"]=="FAIL2" for t in range(1,5)]
        rows.extend(pool.map(lambda task:execute(*task),singles))
    (a.out/"runs.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
