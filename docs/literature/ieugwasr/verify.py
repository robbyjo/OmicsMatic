"""Compare the packaged local GWAS commands to ieugwasr 1.0.0 and a trusted PLINK 1.9."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import zipfile

ROOT = Path(__file__).resolve().parents[3]
SOURCE = {
    "ld_clump.R": "8ba55ed190bc28d1d66e193b4d0b8b035e424fc6041c1eb9a84df6731dcab575",
    "ld_matrix.R": "81b75c46da772b353398526756994f682064490912fde3115c057d998cdeb0b0",
}
R_PROGRAM = """
a <- commandArgs(TRUE)
library(magrittr)
source(file.path(a[1], "ld_matrix.R"))
source(file.path(a[1], "ld_clump.R"))
panel <- a[2]
bin <- a[3]
ids <- read.delim("ids.tsv", colClasses="character")$rsid
for (labels in c("id","alleles")) {
  m <- ld_matrix_local(ids, panel, bin, with_alleles=labels=="alleles")
  write.table(m, paste0(labels,".tsv"), sep="\\t", quote=FALSE, na="NaN", col.names=NA)
}
x <- read.delim("clump.tsv", stringsAsFactors=FALSE)
if (a[4]=="fixture") {
  g <- ld_clump(x, bfile=panel, plink_bin=bin)
  write.table(g, "grouped.tsv", sep="\\t", quote=FALSE, row.names=FALSE)
}
for (kb in c(250,10000)) {
  y <- ld_clump_local(x, kb, 0.01, 1, panel, bin)
  write.table(y$rsid, paste0(kb,".txt"), quote=FALSE, col.names=FALSE, row.names=FALSE)
}
"""

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))

def compare_matrix(original, actual):
    ref, result = read(original), read(actual)
    assert result[0][1:] == ref[0][1:] and len(ref) == len(result) == len(ref[0])
    largest = 0
    undefined = negative = 0
    for i, (a, b) in enumerate(zip(ref[1:], result[1:]), start=1):
        assert a[0] == b[0] == ref[0][i] and len(a) == len(b) == len(ref)
        for v, w in zip(a[1:], b[1:]):
            r, j = float(v), float(w)
            if math.isnan(r):
                assert math.isnan(j), (i, v, w)
                undefined += 1
            else:
                assert math.isfinite(j) and abs(r-j) <= 5.1e-7, (i, v, w)
                largest = max(largest, abs(r-j))
                negative += r < 0
    return dict(variants=len(ref)-1, undefined=undefined, negative=negative, max_error=largest)

def run(args, cwd, code=0):
    p = subprocess.run(args, cwd=cwd, capture_output=True, timeout=300)
    if p.returncode != code:
        raise RuntimeError((p.returncode, (p.stdout + p.stderr)[-1200:]))

def verify(args, work):
    assert all(sha(args.source / name) == value for name, value in SOURCE.items())
    panels = {"fixture": ROOT / "examples/twosamplemr-clump/data/reference"}
    report = dict(jar_sha256=sha(args.jar), source_sha256=SOURCE, plink_sha256=sha(args.plink), panels={})
    if args.mchc:
        meta = json.loads((ROOT / "docs/literature/temr/MCHC-REFERENCES.json").read_text())
        assert sha(args.mchc) == meta["sha256"]
        report["mchc_sha256"] = meta["sha256"]
        with zipfile.ZipFile(args.mchc) as z:
            z.extract("ld/selection.tsv",work)
            for pop in ("EAS","AFR","AMR"):
                for ext in ("bed","bim","fam"):
                    z.extract("ld/"+pop+"."+ext,work)
                panels[pop] = work / "ld" / pop
        script = ROOT / "tools/literature/temr/mchc_ranks.R"
        run([args.rscript,"--vanilla",script,"ld/selection.tsv","ranks.tsv"],work)
        ranks = read(work / "ranks.tsv")[1:]
        assert len(ranks) == 29950
    for key, panel in panels.items():
        path = work / key
        path.mkdir()
        names = [s.split()[1] for s in panel.with_suffix(".bim").read_text().splitlines()]
        if key == "fixture":
            ids = names[::-1] + [names[0],"absent"]
            text = ("rsid\tpval\tid\na\t1e-8\tone\nabsent\t0.999\tsolo\nb\t2e-8\tone\n"
                    "c\t3e-8\ttwo\nfar\t0.001\tone\notherchr\t4e-8\ttwo\na\t0.02\tone\n")
        else:
            ids = [v[0] for v in ranks[:256]][::-1] + ["absent"]
            text = "rsid\tpval\n" + "".join(f"{row[0]}\t{row[1]}\n" for row in ranks)
        (path / "ids.tsv").write_text("rsid\n" + "\n".join(ids) + "\n")
        (path / "clump.tsv").write_text(text)
        (path / "oracle.R").write_text(R_PROGRAM)
        run([args.rscript, "--vanilla", "oracle.R", args.source, panel, args.plink, key],path)

        def cli(op, dest, extra, expected=0):
            run([args.java,"-jar",args.jar,"ieugwasr",op,"--bfile",panel,
                 "--out",dest,*extra,"--no-config","--no-log"],path,expected)
            status=json.loads((path / dest / "analysis-status.json").read_text())
            assert status["exit_code"] == expected
            if expected:
                assert ("SKIP3" if expected==3 else "FAIL2") in (path / dest / "WARNINGS.md").read_text()
                assert not list((path / dest).glob("*.tsv"))

        check = report["panels"][key] = {}
        for labels in ("alleles","id"):
            cli("matrix",labels,["--input","ids.tsv","--labels",labels])
            check[labels] = compare_matrix(path/(labels+".tsv"),path/labels/"matrix.tsv")
        assert check["id"] == check["alleles"]
        common = ["--input","clump.tsv","--plink",args.plink]
        for kb in ("250","10000"):
            cli("clump",kb,[*common,"--kb",kb,"--r2","0.01","--p1","1","--mode","local"])
            retained = [r[0] for r in read(path/kb/"retained.tsv")[1:]]
            expected = (path/(kb+".txt")).read_text().splitlines()
            assert expected == retained, (key,kb,len(expected),len(retained))
            assert len(retained) + len(read(path/kb/"excluded.tsv")) == len(read(path/"clump.tsv"))
            check[kb] = dict(leads=len(retained), ordered_ids_sha256=hashlib.sha256("\n".join(retained).encode()).hexdigest())
        if key == "fixture":
            cli("clump","groups",common)
            ref = read(path/"grouped.tsv")[1:]
            actual = read(path/"groups/retained.tsv")[1:]
            normalize = lambda rows: [(a,float(b),c) for a,b,c in rows]
            assert normalize(ref) == normalize(actual)
            check["grouped_rows"] = len(ref)
            cli("matrix","missing",["--input","absent.tsv"],3)
            cli("matrix","bad",["--input","clump.tsv"],2)
            cli("clump","noplink",["--input","clump.tsv","--plink","absent.exe"],3)
            cli("clump","nohits",[*common,"--mode","local","--p1","1e-25"],2)
            check["exit_codes"] = [3,2,3,2]
    return report

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    for arg in ("jar","source","plink","out","mchc"):
        parser.add_argument("--"+arg,type=lambda p: Path(p).resolve(),required=arg!="mchc")
    args=parser.parse_args()
    with TemporaryDirectory(prefix="ieugwasr-") as temp:
        result=verify(args,Path(temp))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print(result["panels"])
