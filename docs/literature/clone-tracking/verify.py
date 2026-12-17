# SPDX-License-Identifier: GPL-3.0-or-later
"""Public SuperFreq comparison, independent summary checks and R006 figure audit."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import urllib.request

from PIL import Image
import pdfplumber

COMMIT = "fe1831601d8f5399e86cf20d2e41c4a4f2c0fa52"
PACKAGE = "https://raw.githubusercontent.com/ChristofferFlensburg/superFreq/"+COMMIT+"/R/"
PAPER = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/"
PINS = {
    "getStories.R": "35b4e6f7462f6e7feb0d2664f0794d85673e71f760523eabb04988c48503b3df",
    "matchFlagVariants.R": "af45f8497d1bb470bdcfc0a135e73d26e9330461eb96f1b0ae7215669733aec1",
    "runDEexon.R": "c35795113f5a1e352cf04fc5542dbbf98a6abd5468482131d9f98faf701897b0",
    "PMC11549055.1.xml": "ebb601623944632d885da434a8075560aad410860d4137d637bb417d2ebe43c4",
    "41588_2024_1929_MOESM1_ESM.pdf": "5e5061f050a00f2f36307762670f740b504f9a742dde6d7f5e4b3f8f9a58ef56",
    "41588_2024_1929_Fig1_HTML.jpg": "01187b98e79004fa6eb5ba5fa0c14189effe9d323b0cf52ef4868e014b13d5b1",
}

R_CONTROL = r"""library(parallel)
wanted = c("rowsums","colsums","fisherTest","pairScore","storiesToCloneStories",
           "findCloneTree","findChildren","enforceTransitive")
for(f in c("runDEexon.R","matchFlagVariants.R","getStories.R")){
  for(expr in parse(file=f, encoding="UTF-8")){
    if (is.call(expr) && as.character(expr[[1]])[1] %in% c("=","<-") &&
        as.character(expr[[2]])[1] %in% wanted) eval(expr)
  }
}
stopifnot(all(sapply(wanted,exists)))
data = read.delim("estimates.tsv", row.names=1, check.names=FALSE)
events = data.frame(x=seq_len(nrow(data)), row.names=rownames(data))
events$stories = as.matrix(data[,grep("fraction$",names(data)),drop=FALSE])
events$errors = as.matrix(data[,grep("se$",names(data)),drop=FALSE])
out = storiesToCloneStories(events,cpus=1,minDistance=as.numeric(commandArgs(trailingOnly=TRUE)[1]))
tree = findCloneTree(out$cloneStories)
parents = rep("NA",length(out$storyList))
walk = function(node,parent) {
  for (i in names(node)) {
    parents[as.integer(i)] <<- parent
    walk(node[[i]], i)
  }
}
walk(tree, "NA")
options(digits=17)
members = do.call(rbind,lapply(names(out$storyList),function(name) data.frame(event=out$storyList[[name]],cluster=name)))
write.table(members,"members.ref",sep="\t",quote=FALSE,row.names=FALSE)
summary = data.frame(parent=parents,out$cloneStories$stories,out$cloneStories$errors,check.names=FALSE)
write.table(summary,"clusters.ref",sep="\t",quote=FALSE,row.names=FALSE)
trace = read.delim("merges.tsv")
keys = setNames(as.list(rownames(events)),rownames(events))
values = c()
for (i in seq_len(nrow(trace))) {
  left = trace$left_event[i]
  right = trace$right_event[i]
  values = c(values,pairScore(events,keys[[right]],keys[[left]]))
  keys[[right]] = c(keys[[right]],keys[[left]])
  keys[[left]] = NULL
}
writeLines(sprintf("%.17g",values),"distances.ref")
"""


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def write(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(data)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def obtain(source, name):
    file = source / name
    if file.is_file():
        data = file.read_bytes()
    else:
        with urllib.request.urlopen((PACKAGE if name.endswith(".R") else PAPER)+name, timeout=90) as f:
            data = f.read()
    check(sha256(data).hexdigest() == PINS[name], "Check digest for "+name)
    return data


import random
def synthetic():
    rng=random.Random(6)
    data=[["event","D.fraction","D.se","R.fraction","R.se","F.fraction","F.se"]]
    for k,mean in enumerate([(0.89,0.86,0.81),(0.36,0.11,0.02),(0.01,0.57,0.42),
                                   (0.12,0.02,0.001),(0.04,0.21,0.34),(0.23,0.28,0.28),
                                   (0.45,0.46,0.46),(0.1,0.31,0.19)]):
        for j in range(3+k%3):
            row=[f"e{k}_{j}"]
            for x in mean:
                row.extend([round(max(0,x+rng.uniform(-0.016,0.016)),7),round(rng.uniform(0.013,0.042),7)])
            data.append(row)
    return data


def verify(a, root):
    for name in PINS:
        if name.endswith(".R"):
            (root / name).write_bytes(obtain(a.source, name))
    (root / "control.R").write_text(R_CONTROL, encoding="utf-8")
    paper = obtain(a.source, "PMC11549055.1.xml")
    check(b"18 Black patients with paired primary and relapse" in paper, "Study scope")
    with pdfplumber.open(io.BytesIO(obtain(a.source,"41588_2024_1929_MOESM1_ESM.pdf"))) as pdf:
        methods = " ".join(" ".join(p.extract_text().split()) for p in pdf.pages[8:12])
        for phrase in ("customized version of the SuperFreq", "minimum site quality ≥100",
                       "maximum population frequency <0.0001","VAFs <0.01 and genotyped in <50%"):
            check(phrase in methods, phrase)

    def cli(name, op, data, *flags, code=0):
        out = root / name
        file = root / (name+".tsv")
        if data is not None:
            write(file, data)
        p = subprocess.run([a.java, "-jar", a.jar, "clone-tracking", op, "--input", file,
                            "--out", out, *flags, "--no-config", "--no-log"],
                           capture_output=True, cwd=root, timeout=100)
        check(p.returncode == code, (op, code, p.stderr[-750:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, name)
            check(not any((out / f).exists() for f in ["members.tsv","clusters.tsv","profiles.tsv","screen.tsv"]),
                  "Unexpected results after diagnostic")
        return out

    errors, cases = [], []
    for i, cutoff in enumerate((2.3263478740408408, 0.15, 8.0)):
        data = synthetic()
        if i:
            data = [data[0]] + random.Random(i).sample(data[1:], len(data)-1)
        write(root/"estimates.tsv", data)
        out = cli("track"+str(i), "track", data, *([] if i==0 else ["--cutoff",str(cutoff)]))
        shutil.copyfile(out/"merges.tsv", root/"merges.tsv")
        reference = subprocess.run([a.rscript, "--vanilla", "control.R", str(cutoff)],
                                   cwd=root, capture_output=True, timeout=120)
        check(reference.returncode == 0, reference.stderr[-800:])
        members = table(out/"members.tsv")
        check(members == table(root/"members.ref") and len(members)==len(data)-1, "R event membership")
        with (root/"clusters.ref").open(encoding="utf-8") as stream:
            ref = list(csv.reader(stream, delimiter="\t"))[1:]
        clusters, estimates = table(out/"clusters.tsv"), table(out/"trajectories.tsv")
        check(len(ref)==len(clusters) and len(estimates)==3*len(ref), "R cluster count")
        check(len(table(out/"merges.tsv"))==len(members)-len(ref), "Merge count")
        for row, (parent, *values) in zip(clusters, ref):
            check(row["initial_parent"] == parent, ("R parent", row, parent))
            errors.append(abs(float(row["change"])-(float(values[2])-float(values[0]))))
        distances = [float(x) for x in (root/"distances.ref").read_text().splitlines()]
        log = table(out/"merges.tsv")
        check(len(log) == len(distances), "Distance count")
        errors.extend(abs(float(r["distance"])-expected) for r,expected in zip(log,distances))
        violations = 0
        for j, row in enumerate(estimates):
            sample = j%3
            values = ref[j//3]
            check(row["sample"] == ["D","R","F"][sample], "Sample order")
            errors.append(abs(float(row["fraction"])-float(values[1+sample])))
            errors.append(abs(float(row["se"])-float(values[4+sample])))
            lower = sum(max(0, float(c[1+sample])-1.5*float(c[4+sample])) for c in ref if c[0]==row["cluster"])
            upper = float(values[1+sample])+1.5*float(values[4+sample])
            errors.extend([abs(float(row["child_lower_sum"])-lower), abs(float(row["parent_upper"])-upper)])
            check(int(row["violation"]) == (lower>upper), "Child sum")
            violations += lower>upper
        cases.append(dict(events=len(members), clusters=len(ref), samples=3, violations=violations, cutoff=cutoff))
    check(max(errors)<1e-12, "R estimates")

    # One representative per distinct profile, with synthetic metadata to isolate the encoding check.
    picture = Image.open(io.BytesIO(obtain(a.source,"41588_2024_1929_Fig1_HTML.jpg"))).convert("RGB")
    check(picture.size == (684,1056), "Fig. 1b dimensions")
    columns = [
        ([108,126,145,164],[562,585,605],["100","000","110","101"]),
        ([344,364,384,405],[563,588,610],["110","000","100","101"]),
        ([578,605,632],[566,603],["10","00","01"])]
    header = "marker nonsynonymous intronic reviewed vaf".split()
    markers = root / "checks.tsv"
    for i,(xs,ys,expected) in enumerate(columns):
        patterns = ["".join("1" if picture.getpixel((x,y))[1]<190 else "0" for y in ys) for x in xs]
        check(patterns==expected, ("Fig. 1b",patterns))
        keys = [f"m{j}" for j in range(len(ys))]
        write(markers, [header] + [[k,1,0,1,0.2] for k in keys])
        data = [["cell",*keys]] + [[f"c{j}", *s] for j,s in enumerate(patterns)]
        out = cli(f"fig{i}", "cells", data, "--markers", markers, "--filter", "both")
        check([r["profile"] for r in table(out/"profiles.tsv")] == sorted(expected), "Displayed profiles")

    write(markers,[header, ["x",1,0,1,0.01], ["y",1,0,1,0.009], ["z",1,0,1,0.001],
                   ["u",1,0,1,0.03], ["a",0,0,1,0.15], ["b",1,1,1,0.2], ["c",1,0,0,0.31]])
    cell = [["cell","x","y","z","u","a","b","c"],["i",1,2,1,1,0,0,0],["j",0,1,"NA","NA",0,0,0],
            ["k","NA",0,"NA","NA",0,0,0],["l","NA",0,"NA","NA",0,0,0]]
    for mode, ids, patterns in [("both",["x","y","u"],["111"]),("either",["x"],["0","1"])]:
        out = cli(mode,"cells",cell,"--markers",markers,"--filter",mode)
        check([r["marker"] for r in table(out/"markers.tsv") if r["decision"]=="keep"]==ids, "Threshold mode")
        check([r["profile"] for r in table(out/"profiles.tsv")]==patterns, "Missingness")

    head = "sample event quality max_population_af normal_present alt_count vaf coding splice_distance".split()
    controls = [head,["D","e1",100,"0.000099",0,4,0.02,0,3],["R","e1",100,0,0,4,0.02,1,"NA"],
                ["D","e2",99,"0.0001",1,3,0.019,0,4]]
    screen = cli("exome","screen",controls)
    check([x["decision"] for x in table(screen/"screen.tsv")]==["pass","pass","quality,population,normal,count,vaf,location"],
          "Exome thresholds")
    cli("missing","track",None,code=3)
    cli("invalid","track",[synthetic()[0],["e1",0,0,0,0.1,0.1,0.1]],code=2)
    cli("duplicate","cells",cell+[cell[-1]],"--markers",markers,"--filter","both",code=2)
    return dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), source_sha256=PINS, upstream=COMMIT,
                comparisons=cases, numeric_checks=len(errors), max_abs_error=max(errors),
                fig1b_profiles=sum(len(k) for k,_,_ in columns), fig1b_bits=sum(len(k)*len(y) for k,y,_ in columns),
                cell_counts_reproduced=False, original_customization=False,
                diagnostics={"missing":3,"invalid_se":2,"duplicate_cell":2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, required=True, type=lambda x: Path(x).absolute())
    parser.add_argument("--rscript", default=shutil.which("Rscript"))
    args = parser.parse_args()
    check(args.rscript, "Supply --rscript PATH")
    check(not args.out.exists(), "Use a new output file")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="clone-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["comparisons"], result["max_abs_error"])
