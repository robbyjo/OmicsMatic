"""Compare Java-driven scIB and AnnotationDbi against direct synthetic references."""
import csv
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def verify(jar, rscript, target):
    target.mkdir()
    def run(name, prefix, args, code):
        out=target/name
        p=subprocess.run(["java","-jar",jar,*prefix,*args,"--out",out,"--no-log","--no-config"],
                         capture_output=True,timeout=360)
        assert p.returncode==code,(p.returncode,p.stderr[-680:])
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==code
        if code:
            assert (out/"WARNINGS.md").is_file() and not (out/"metrics.tsv").exists()
        return out
    s=["scib","benchmark"]
    args=["--pre","before.h5ad","--embedding","corrected","--python",sys.executable,"--post","after.h5ad"]
    scores=run("bench",s,args,0)
    run("wrong",s,args[:-1]+["wrong.h5ad"],2)
    run("absent",s,args[:-3]+["no-python","--post","after.h5ad"],3)
    expected={r["metric"]:float(r["value"]) for r in rows(Path("metrics.ref"))}
    observed={r["metric"]:float(r["value"]) for r in rows(scores/"metrics.tsv")}
    assert expected.keys()==observed.keys() and len(expected)==6
    delta={k:abs(expected[k]-observed[k]) for k in observed}
    assert all(math.isfinite(d) and d<=1e-7 for d in delta.values()),delta
    versions={r["package"]:r["version"] for r in rows(scores/"versions.tsv")}
    assert versions["scib"]=="1.1.4"
    ann=["atlas-cells","symbols"]
    live=run("symbols",ann,["--dge","dge.tsv","--rscript",rscript],0)
    replay=run("replay",ann,["--dge","dge.tsv","--mapping",live/"mapping.tsv"],0)
    reference=rows(Path("symbols.ref"))
    assert rows(live/"annotated.tsv")==rows(replay/"annotated.tsv")==reference
    assert len(reference)==6 and sum(r["gene"]=="Unknown" for r in reference)==2
    versions.update({r["package"]:r["version"] for r in rows(live/"versions.tsv")})
    with jar.open("rb") as f:
        jar_sha256=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(jar_sha256=jar_sha256,versions=versions,errors=delta,
                aligned_symbols=len(reference),unmapped_rows=2,scib_codes=[0,2,3])


if __name__=="__main__":
    jar,rscript,work=map(Path,sys.argv[1:])
    print(json.dumps(verify(jar,rscript,work)))
