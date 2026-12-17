"""Compare normalized-intensity GenCall scoring with pinned MIT idat2gtc C routines."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import random
import subprocess
import tempfile
import json
import struct

REV = "cc4898976c11dda6c7bfb3473d13afea11c48a1c"
SHA = "f79d25328fbc76d89c56e74dc69c8b7518478bdab28dce1297aa30cd7d2e3256"


def require(flag, why):
    if not flag:
        raise ValueError(why)


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def build_reference(folder, args):
    source = args.source / "idat2gtc.c"
    require(digest(source) == SHA, "Restore idat2gtc.c at " + REV)
    lines = source.read_text(encoding="utf8").splitlines(keepends=True)
    # Keep the license and use the unmodified types, polar transform,
    # likelihood, preliminary score and final confidence functions.
    code = "".join(lines[:25]) + r"""
#define _GNU_SOURCE
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <float.h>
#include <string.h>
#include <math.h>
#ifndef M_2_PI
#define M_2_PI 0.63661977236758134308
#define M_2_SQRTPI 1.12837916709551257390
#define M_SQRT1_2 0.70710678118654752440
#endif
#define error(msg) abort()
"""
    for first, last in ((1505, 1528), (1746, 1748), (2947, 3302)):
        code += "".join(lines[first-1:last]) + "\n"
    code += r"""
int main(void) {
    float x,y,cut;
    int only;
    ClusterRecord c = {0};
    ClusterStats *states[] = {&c.aa_cluster_stats,&c.ab_cluster_stats,&c.bb_cluster_stats};
    while(scanf("%f%f%f%d%f%f", &x,&y,&cut,&only,&c.cluster_score.total_score,
                &c.intensity_threshold)==6) {
        for (int i=0;i<3;i++) {
            ClusterStats *s = states[i];
            if (scanf("%d%f%f%f%f",&s->N,&s->theta_mean,&s->theta_dev,&s->r_mean,&s->r_dev)!=5) return 1;
            if(s->r_dev < 0.1f) s->r_dev = 0.1f;
        }
        float t, r;
        norm_x_y2ilmn_theta_r(x,y,&t,&r);
        uint8_t gt = 0;
        float pre = compute_score_call_prelim(r,t,&c,&gt);
        float score = (float)gencall_score_map(pre);
        if(isnan(score)) score = 0;
        printf("%d %d %.12g %.12g %.12g\n",gt,(only || score < cut) ? 0 : gt, score,t,r);
    }
    return 0;
}
"""
    unit, exe = folder / "reference.c", folder / "reference.exe"
    unit.write_text(code, encoding="utf8")
    command = [str(args.cc)]
    if args.cc.stem.lower() == "zig":
        command.append("cc")
    subprocess.run(command + ["-std=c11", "-ffp-contract=off", "-O2", str(unit), "-lm", "-o", str(exe)],
                   check=True, cwd=folder, timeout=360)
    return exe

def egt(path, markers):
    # Small BPF-style EGT file, version 3 with block 9. All names fit in one length byte.
    with path.open("wb") as stream:
        def ints(*values):
            stream.write(struct.pack("<%di" % len(values), *values))

        def floats(*values):
            stream.write(struct.pack("<%df" % len(values), *values))

        def text(value):
            data = value.encode("ascii")
            stream.write(bytes([len(data)]) + data)

        ints(3)
        for label in ("test", "cluster", "call", "norm", "date"):
            text(label)
        stream.write(b"\x01")
        text("test.bpm")
        ints(9)
        text("batch")
        ints(len(markers))
        for name, score, threshold, states in markers:
            ints(*(s[0] for s in states))
            for k in (4, 3, 2, 1):
                floats(*(s[k] for s in states))
            floats(threshold, *([0] * 14))
        for name, score, threshold, states in markers:
            floats(0.9, score, score)
            stream.write(b"\x00")
        for _ in markers:
            text("")
        for name, *_ in markers:
            text(name)
        ints(*range(1, len(markers)+1))
        for name, score, threshold, states in markers:
            ints(*(s[0] for s in states))
        ints(*range(1, len(markers)+1))


def data(folder):
    rng = random.Random(186)
    markers, cases = [], []
    for index in range(64):
        score = rng.uniform(.1, 1)
        threshold = .16 if index % 3 else 0
        first = ((120, .04, .02, 1.3, .10), (52, .50, .03, 1.25, .19), (11, .96, .02, 1.1, .2))
        states = [(rng.randrange(1, 120) if i<=index%3 else 0,
                   rng.uniform(.02,.17)+i*.39, rng.uniform(.005,.145),
                   rng.uniform(.3,2.2), rng.uniform(.01,.39)) for i in range(3)]
        if index == 0:
            score, states = .91, first
        if index == 1:
            states = [(n,theta,.1,1,.1) for n,theta in [(50,0),(50,.5),(50,1)]]
        markers.append(("probe%d" % index,score,threshold,states))
    egt(folder / "model.egt", markers)
    samples = ["s%d" % i for i in range(48)]
    with (folder / "array.tsv").open("w", newline="") as fp:
        w = csv.writer(fp, delimiter="\t")
        w.writerow(["Name","Chr","Position","intensity_only"]+[s+k for s in samples for k in [".X",".Y"]])
        for index,(name,score,threshold,states) in enumerate(reversed(markers)):
            xy = [(0,0),(1,0),(0,1),(.5,.5),(.0001,.01),(.16,0),(1,1),(4,2)]
            for i in range(len(samples)-len(xy)):
                r = rng.uniform(.01,2.9)
                angle = rng.random()*math.pi/2
                xy.append((r*math.cos(angle), r*math.sin(angle)))
            w.writerow([name,"1",index+1,0]+[v for pair in xy for v in pair])
            for sample,(x,y) in zip(samples,xy):
                cases.append((name,sample,[x,y,.15,0,score,threshold]+[v for state in states for v in state]))
        w.writerow(["intensity", "X", 2, 1]+[.5]*2*len(samples))
    return cases


def rows(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def check(args, folder):
    exe = build_reference(folder,args)
    cases = data(folder)
    payload = "".join(" ".join(map(str,case))+"\n" for _,_,case in cases)
    ref = subprocess.run([str(exe)],input=payload, capture_output=True, text=True,
                         cwd=folder, check=True, timeout=90).stdout.splitlines()
    require(len(ref)==len(cases), "C reference row count")

    def run(name,*options,code=0):
        dest = folder / name
        command = [str(args.java),"-jar",str(args.jar),*options,"--out",str(dest),"--no-config","--no-log"]
        p = subprocess.run(command, capture_output=True, text=True, cwd=folder,timeout=100)
        require(p.returncode==code, (name,p.returncode,p.stderr[-400:]))
        if code:
            require(("SKIP3" if code==3 else "FAIL2") in p.stderr, "Missing diagnostic")
            require(not (dest/"calls.tsv").exists(), "Partial results")
        return dest

    direct = run("binary","gencall","call","--input","array.tsv","--egt","model.egt")
    exported = run("model","gentrain","clusters","--egt","model.egt")
    tables = run("tables","gencall","call","--input","array.tsv","--clusters",str(exported/"clusters.tsv"))
    for name in ["calls.tsv","samples.tsv","roster.txt","assay.txt","zcall.tsv"]:
        require(digest(direct/name)==digest(tables/name),name)
    obs = rows(direct/"calls.tsv")
    require(len(obs)==len(ref),"Genotype row count")
    names = ["NC","AA","AB","BB"]
    per_type = dict.fromkeys(names,0)
    score_error, polar_error = 0.,0.
    for row,line,(marker,sample,values) in zip(obs,ref,cases):
        g,call,score,t,r = line.split()
        require(row["marker"]==marker and row["sample"]==sample, "Input order")
        require(row["genotype"]==names[int(call)] and row["candidate"]==names[int(g)], (row,line,values))
        per_type[row["genotype"]]+=1
        score_error = max(score_error,abs(float(row["GC Score"])-float(score)))
        for field,value in [("theta",t),("r",r)]:
            if math.isnan(float(value)):
                require(row[field]=="NA",row)
            else:
                polar_error=max(polar_error,abs(float(row[field])-float(value)))
    require(score_error<2e-6 and polar_error<3e-7 and min(per_type.values())>0,(score_error,polar_error,per_type))

    rates = run("qc","gentrain","call-rates","--calls",str(direct/"calls.tsv"),"--assay-markers",
                str(direct/"assay.txt"),"--sample-roster",str(direct/"roster.txt"),"--min-call-rate","0.98")
    compare = rows(rates/"sample-call-rates.tsv")
    require(len(compare)==48,"GenTrain call rates")
    qc = {row["sample"]:row for row in rows(direct/"samples.tsv")}
    for record in compare:
        other = qc[record["sample"]]
        require(other["called"]==record["called"] and other["assayed"]==record["assayed"]=="64",record)
    limits = folder/"limits.tsv"
    limits.write_text("SNP\tTx\tTy\n"+"".join("probe%d\t0.3\t0.3\n" % i for i in range(64)))
    rescue = run("zcall","zcall","call","--report",str(direct/"zcall.tsv"),"--thresholds",str(limits))
    expected_rescue = {}
    for row,(marker,sample,values) in zip(obs,cases):
        if row["genotype"]=="NC":
            x,y = values[:2]
            if max(x,y)>.3:
                expected_rescue[marker,sample]="AA" if y<=.3 else "BB" if x<=.3 else "AB"
    actual = rows(rescue/"rescued.tsv")
    require({(r["marker"],r["sample"]):r["zcall"] for r in actual}==expected_rescue and
            len(actual)==len(expected_rescue)>0, "zCall handoff")
    run("missing","gencall","call","--input","array.tsv","--egt","missing.egt",code=3)
    (folder/"bad.tsv").write_text("bad\n")
    run("bad","gencall","call","--input","bad.tsv","--egt","model.egt",code=2)
    return dict(jar_sha256=digest(args.jar),upstream_commit=REV,source_sha256=SHA,synthetic=True,
                compared=len(obs),genotypes=per_type,max_abs_score_error=score_error,max_abs_polar_error=polar_error,
                markers=64,samples=48,excluded_intensity_only=1,equal_binary_and_table=True,
                matched_genTrain_samples=len(compare),matched_zcall_rescues=len(actual),
                missing_model=3,invalid_header=2)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for key in ["source","java","jar","cc","out"]:
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    for key in ["source","java","jar","cc"]:
        setattr(args,key,getattr(args,key).resolve(strict=True))
    with tempfile.TemporaryDirectory() as td:
        report=check(args,Path(td))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")
    print(report)
