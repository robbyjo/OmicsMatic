"""Compare every original product, including raw binary segment indices, to the packaged CLI."""
import collections
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from original_profiles import PROFILES
from original_install import sha

FLAGS={"-2":"ibd2","-hbd":"hbd","-printCoef":"print-coef","-bin":"binary","-gzip":"gzip","-noFamID":"no-fam-id","-noConvert":"no-convert"}
NUM={"-mL":"min-length","-mL2":"min-length2","-mLH":"min-length-hbd","-mt":"min-markers","-mt2":"min-markers2","-mtH":"min-markers-hbd","-er":"error-rate","-er2":"error-rate2","-erH":"error-rate-hbd","-t":"threads","-chr":"chromosome"}
def unpack(p):
    return gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()
def argv(work,jar,panel,options,out):
    flags=[]
    args=iter(options)
    for arg in args:
        if arg in FLAGS: flags += ["--"+FLAGS[arg],"true"]
        else: flags+=["--"+NUM[arg],next(args)]
    return ["java","-jar",str(jar),"ibis","original","--bfile",str(work/panel),"--out",str(out),*flags]
def main(work,jar,tag,receipt=None):
    results={}
    outdir=work/tag
    outdir.mkdir()
    for name,(panel,options) in PROFILES.items():
        out=outdir/name
        with (outdir/f"{name}.log").open("w") as log:
            subprocess.run(argv(work,jar,panel,options,out),stdout=log,stderr=subprocess.STDOUT,check=True)
        direct=work/"direct"/name
        comparisons={}
        for file in sorted(direct.glob("ibis.*")):
            a,b=unpack(file),unpack(out/"original"/file.name)
            if ".bseg" in file.name:
                assert a==b,name
                comparisons[file.name]={"uncompressed_bytes":len(a),"content":"identical binary bytes"}
            else:
                left=collections.Counter(a.splitlines()); right=collections.Counter(b.splitlines())
                assert left==right,(name,file.name)
                comparisons[file.name]={"lines_including_headers":sum(left.values()),"content":"identical row multiset","same_row_order":a==b}
        summary=dict(line.split("\t") for line in (out/"summary.tsv").read_text().splitlines()[1:])
        status=json.loads((out/"analysis-status.json").read_text())
        warnings=(out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").exists() else ""
        expected={"empty":"zero pairwise segments","physical-fallback":"derived its genetic distances from physical","large-source":"at most 32"}.get(name)
        if expected: assert expected in warnings
        assert status["exit_code"]==0
        results[name]={"status":status["status"],"product_comparisons":comparisons,"original_status_zero":True,
                       "rows":{k:int(v) for k,v in summary.items()},"expected_warning":expected}
    output={"status":"PASS","jar_sha256":sha(jar),"source_release":"1.20.9","profiles":results,"genuine_inputs":["P180 published Illumina array, 23 samples (22 autosomes)","P180 published hs37d5 sequence VCF, 36 samples (chromosome 22)"],
            "scope":"Raw upstream data are compared byte-for-byte for BSEG and by complete row multiset for all text. Parallel emission order can differ. The large direct run reproduces a demonstrated upstream defect; compare ORIGINAL-LARGE-PANEL.json."}
    (receipt or work/"ORIGINAL-COMPARISON.json").write_text(json.dumps(output,indent=2)+"\n")
if __name__=="__main__": main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
