"""Compare the packaged GenWin command with direct GenWin 1.0 calls on its maize example."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit("Run without -O to retain scientific checks.")
parser = argparse.ArgumentParser(description=__doc__)
for name in ("java","jar","rscript","work","receipt"):
    parser.add_argument("--"+name,type=lambda x: Path(x).resolve(),required=True)
a = parser.parse_args()
root = a.work
root.mkdir(parents=True)
assert not a.receipt.exists()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def command(name,mode,*args,expected=0):
    out = root/name
    proc = subprocess.run([a.java,"-jar",a.jar,"genwin",mode,*args,"--out",out,
                           "--no-config","--no-log"],cwd=root,capture_output=True,text=True,timeout=240)
    assert proc.returncode==expected,(name,proc.returncode,proc.stderr)
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected
    if expected:
        assert ("FAIL2" if expected==2 else "SKIP3") in proc.stderr
        assert not list(out.glob("*.tsv"))
    return out


reference = r'''
library(GenWin)
stopifnot(packageVersion("GenWin")=="1.0")
data(chr6,package="GenWin")
x <- chr6$Position[1:950]
y <- chr6$Fst[1:950]
stopifnot(!anyNA(y),all(diff(x)>0))
writeLines(c("position\tscore",sprintf("%.17g\t%.17g",x,y)),"input.tsv")
writeLines(c(R.version.string,paste("GenWin",packageVersion("GenWin")),
             paste("pspline",packageVersion("pspline"))),"versions.txt")
save_result <- function(key,fit) {
    write.table(data.frame(position=fit$breaks),paste0(key,"-breaks.tsv"),sep="\t",
                row.names=FALSE,quote=FALSE)
    write.table(fit$windowData,paste0(key,"-windows.tsv"),sep="\t",
                row.names=FALSE,quote=FALSE,na="NaN")
}
save_result("default",GenWin::splineAnalyze(Y=y,map=x))
save_result("coarse",GenWin::splineAnalyze(Y=y,map=x,smoothness=10000,method=3))
save_result("custom",GenWin::splineAnalyze(Y=y,map=x,smoothness=10000,method=3,mean=-.02,s2=.015))
save_result("alternate",GenWin::splineAnalyze(Y=y,map=x,smoothness=10000,method=4))
'''
script = root/"direct.R"
script.write_text(reference,encoding="utf8")
subprocess.run([a.rscript,"--vanilla",script],cwd=root,check=True,timeout=240)
track = root/"input.tsv"
assert len(track.read_text().splitlines())==951


def load(path,header):
    with path.open(encoding="utf8",newline="") as f:
        first,*rows = csv.reader(f,delimiter="\t")
    assert first==header and all(len(r)==len(header) for r in rows),path
    return [list(map(float,r)) for r in rows]


def windows(path):
    return load(path,["WindowStart","WindowStop","SNPcount","MeanY","Wstat"])


def check(expected,actual):
    error = 0.
    for left,right in zip(expected,actual,strict=True):
        assert left[:3]==right[:3]
        for x,y in zip(left[3:],right[3:],strict=True):
            if math.isnan(x):
                assert math.isnan(y) and left[2]==0
            else:
                assert math.isfinite(y) and abs(x-y)<1e-11,(left,right)
                error = max(error,abs(x-y))
    return error


reports = {}
versions = (root/"versions.txt").read_text().splitlines()
for key,count,extra in [
    ("default",27,[]),
    ("coarse",27,["--smoothness","10000","--method","3"]),
    ("custom",27,["--smoothness","10000","--method","3","--mean","-0.02","--variance","0.015"]),
    ("alternate",35,["--smoothness","10000","--method","4"])
]:
    ref_breaks = root/(key+"-breaks.tsv")
    ref_windows = windows(root/(key+"-windows.tsv"))
    assert len(ref_windows)==count+1
    fit = command(key+"-fit","fit","--input",track,"--rscript",a.rscript,*extra)
    assert (fit/"versions.txt").read_text().splitlines()==versions
    breaks = load(fit/"breaks.tsv",["position"])
    assert len(breaks)==count and breaks==load(ref_breaks,["position"])
    params = extra[4:] if key=="custom" else []
    summary = command(key+"-summary","summarize","--input",track,"--breaks",ref_breaks,*params)
    checks = {name:check(ref_windows,windows(file)) for name,file in
              [("provider",fit/"provider.tsv"),("fit",fit/"windows.tsv"),("summarize",summary/"windows.tsv")]}
    empty = sum(r[2]==0 for r in ref_windows)
    if empty:
        for out in (fit,summary):
            assert "empty windows" in (out/"WARNINGS.md").read_text()
    reports[key] = dict(inflections=count,windows=count+1,empty=empty,max_absolute_error=checks)

# Points exactly on a boundary belong to both windows. Test each moment override independently.
tiny = root/"tiny.tsv"
bp = root/"cuts.tsv"
tiny.write_text("position\tscore\n10\t1\n20\t2\n30\t3\n")
bp.write_text("position\n20\n22\n25\n")
for case,args,mu,s2 in [("mean",["--mean","0"],0,1),("variance",["--variance","4"],2,4)]:
    out = command(case,"summarize","--input",tiny,"--breaks",bp,*args)
    expected = [[10,20,2,1.5,(1.5-mu)/math.sqrt(s2/2)],[20,22,1,2,(2-mu)/math.sqrt(s2)],
                [22,25,0,math.nan,math.nan],[25,30,1,3,(3-mu)/math.sqrt(s2)]]
    check(expected,windows(out/"windows.tsv"))
    warning = (out/"WARNINGS.md").read_text()
    assert "boundary observations twice" in warning and "empty windows" in warning

command("unavailable","fit","--input",track,"--rscript",root/"absent",expected=3)
command("zero","summarize","--input",tiny,"--breaks",bp,"--variance","0",expected=2)
bp.write_text("position\n20\n20\n")
command("duplicate","summarize","--input",tiny,"--breaks",bp,expected=2)
tiny.write_text("position\tscore\n10\t1\n9\t2\n30\t3\n")
command("order","fit","--input",tiny,"--rscript",a.rscript,expected=2)
report = dict(tool="genwin",jar_sha256=sha(a.jar),verifier_sha256=sha(Path(__file__)),
              fixture="GenWin 1.0 maize chr6 rows 1 to 950",versions=versions,comparisons=reports,
              boundary_counted_twice=True,independent_moment_overrides=True,exit_codes=[0,2,3])
with a.receipt.open("x",encoding="utf8") as f:
    print(json.dumps(report,indent=2),file=f)
print(report)
