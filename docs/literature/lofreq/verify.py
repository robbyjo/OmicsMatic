# SPDX-License-Identifier: GPL-3.0-or-later
"""R019 numerical audit on synthetic anonymous probability and count summaries."""
import argparse
import csv
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import comb, exp, log10
import os
from pathlib import Path
import random
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen


ROOT = "https://raw.githubusercontent.com/"
LF = ROOT + "CSB5/lofreq/8fe42b04dcd9775fb618d8004649421c0632b35c/src/"
ARCH = ROOT + "kbolton-lab/ArCH/8578d6c0763022cc900ac7966e455b013d726e26/"
PUBLISHED = ROOT + "kbolton-lab/PARPCarbo_CH/a2023efc2d0cf73ba67271f7b58673febd577997/data/"
PINS = {
    "snpcaller.c": (LF+"lofreq/snpcaller.c","ee319a1003e79fc9801e8e8eb362c0855aca18b8e4185b96a99f52e50de2478b"),
    "utils.h": (LF+"lofreq/utils.h","0d1621593cf096f0de92bb18245e40b7bcb9dc0b5a546ca78d64296a6a209fcd"),
    "lofreq_filter.c": (LF+"lofreq/lofreq_filter.c","7e1d3b5247f789717581a1f7bdc11f8bb455203ba5f55ee450ba4eed008774d2"),
    "lofreq_call.c": (LF+"lofreq/lofreq_call.c","852a267d009a6ecf4f0784527ce4423b73ccba29231a63df26e6febe67843007"),
    "parallel.py": (LF+"scripts/lofreq2_call_pparallel.py","8267f0f8a143f86afad2f4fef552699765c04c4b00c55fa605b9f8fdb3131991"),
    "workflow.wdl": (ARCH+"WDL/ArCH.wdl","384c2e1f1b58f01a41319de804d0fcdc819de520c3ece55e55be3db582a1328d"),
    "annotate.R": (ARCH+"R_Docker/annotate/ArCHAnnotationScript.R","5e6323e7ae5dc7cb45258ce83c634438fa430b898a3cd7e06adad2d9dbcdaa75"),
    "combine.R": (ARCH+"R_Docker/combine/ArCHCombine.R","45f896b3620850737cb69680256c46584cf9b2c5484f640a9a91f4dbe94e8fbe"),
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_sources(folder):
    data = {}
    for name, (url, digest) in PINS.items():
        path = folder / name
        if path.is_file():
            b = path.read_bytes()
        else:
            with urlopen(url, timeout=60) as f:
                b = f.read(2_000_001)
        require(sha256(b).hexdigest() == digest, "Check source version of "+name)
        data[name] = b.decode()
    for name, expected in {
        "lofreq_call.c": ["pvalue * (double)conf->bonf_subst < conf->sig", "PROB_TO_PHREDQUAL(pvalue)"],
        "lofreq_filter.c": ["var->qual<snvqual_filter->thresh", "var->qual<indelqual_filter->thresh"],
        "parallel.py": ["sig_opt = 0.01", "sig_opt/float(sub_bonf)", "sig_opt/float(indel_bonf)"],
        "annotate.R": ["gt_AD_ref_lofreq", "gt_AD_alt_lofreq", "gt_AF_lofreq = as.numeric(as.character(AF))"],
        "combine.R": ["AltFwd_Lofreq", "gt_AD_alt_Lofreq", "pon_pvalue_Lofreq"],
        "workflow.wdl": ["2.114164905e-6", "PON_FISHER<=", "lofreq call-parallel"]
    }.items():
        require(all(s in data[name] for s in expected), name)
    return data


def invoke(cmd, folder, expected=0, text="", env=None):
    reply = subprocess.run(cmd, cwd=folder, text=True, input=text, timeout=120,
                           capture_output=True, env=env)
    require(reply.returncode == expected, str(cmd[0])+" "+reply.stderr[-600:])
    return reply.stdout


def write_table(path, header, data):
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def read_table(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def review(a, folder, op, name, expected=0):
    dst = folder/name
    invoke([a.java, "-jar", a.jar, "lofreq", op, "--input", folder/(name+".tsv"),
            "--out", dst, "--no-config", "--no-log"], folder, expected)
    require(json.loads((dst/"analysis-status.json").read_text())["exit_code"] == expected, name)
    require((dst/"summary.tsv").exists() == (expected == 0), name)
    return dst


def cut(src,*pairs):
 lines=src.splitlines()
 return ''.join('\n'.join(lines[a-1:b])+'\n' for a,b in pairs)
def c_test(text,macro):
 return "#include <math.h>\n#include <float.h>\n#include <assert.h>\n#include <stdio.h>\n#include <stdlib.h>\n#include <fenv.h>\n#include <errno.h>\n#define TIMING 0\n#define MIN(a,b) ((a)<(b)?(a):(b))\n"+cut(macro,(45,45))+cut(text,(61,61),(679,687),(817,958),(1006,1049))+"int main(void) {\n    int N,K;\n    long long b;\n    while(scanf(\"%d%d%lld\",&N,&K,&b)==3) {\n        double *p=malloc(N*sizeof(*p));\n        for(int i=0;i<N;i++)if(scanf(\"%lf\",&p[i])!=1)return 1;\n        long double y,x;\n        double *a=poissbin(&y,p,N,K,b,.01), *r=poissbin(&x,p,N,K,1,2.0);\n        printf(\"%.17g %.17g %d %d\\n\",a[K],r[K],PROB_TO_PHREDQUAL(x),y*b<.01);\n        free(a);free(r);free(p);\n    }\n    return 0;\n}\n"


def exact_tail(probabilities, k):
    # Full generating polynomial, without prefix pruning or log transforms.
    with localcontext() as ctx:
        ctx.prec = 80
        masses = [Decimal(1)]
        for p in probabilities:
            v = Decimal.from_float(p)
            masses = [x*(1-v)+y*v for x,y in zip(masses+[0], [0]+masses)]
        return float(sum(masses[k:]))


def probability_checks(a, folder, data):
    rng = random.Random(2091)
    cases = [
        (1, [0.0], [1], 1, 1), (1, [1.0], [1], 1, 2),
        (1, [0.01], [1], 1, 1), (1, [0.1,0.2,0.3], [1,1,1], 1, 1),
        (1, [1e-30], [1], 1, 14), (6, [.913], [6], 1, 6),
        (110, [.0007], [110], 5, 1100), (3, [.2,.01], [2,3], 10, 54),
        (2, [.019,.0007,.35], [2,2,2], 1, 3)
    ]
    for j in range(160):
        n = rng.randint(1,7)
        ps = [rng.randint(1,3000)/10000 for _ in range(n)]
        ns = [rng.randint(1,7) for _ in ps]
        k = rng.randint(1,sum(ns))
        local = rng.choice([1,3,17,67])
        cases.append((k,ps,ns,local,local+rng.randrange(60000)))
    items = []
    payload = ""
    expanded = []
    for i,(k,p,n,l,t) in enumerate(cases):
        elements = [v for v,m in zip(p,n) for _ in range(m)]
        expanded.append(elements)
        payload += f"{len(elements)} {k} {l} "+" ".join(map(str,elements))+"\n"
        items.append([f"e{i}",k,",".join(map(str,p)),",".join(map(str,n)),l,t])
    header = "evidence_id observed probabilities multiplicities local_tests family_tests"
    write_table(folder/"prob.tsv", header, items)
    dst = review(a,folder,"tail","prob")
    rows = read_table(dst/"tails.tsv")
    env = dict(os.environ)
    env["PATH"] = str(Path(a.cc).parent)+os.pathsep+env["PATH"]
    exe = folder/("numeric.exe" if os.name == "nt" else "numeric")
    (folder/"numeric.c").write_text(c_test(data["snpcaller.c"],data["utils.h"]))
    invoke([a.cc,"-O2","-std=gnu99","numeric.c","-o",exe.name,"-lm"],folder,env=env)
    crows = invoke([exe],folder,text=payload,env=env).splitlines()
    scope = dict(log10=log10)
    exec(cut(data["parallel.py"],(54,70)),scope)
    require(len(crows)==len(rows)==len(cases), "trial count")
    errors, pruned, independent = [], 0, []
    for i, (line, item, case) in enumerate(zip(crows,rows,cases)):
        k, ps, ns, local, total = case
        first, full, quality, below = line.split()
        errors.append(abs(float(full)-float(item["full_log_p"])))
        if item["source_p"] != "NA":
            errors.append(abs(float(item["source_p"])-exp(float(first))))
        require(int(item["quality"]) == int(quality), f"quality {i} {quality} {item}")
        threshold = scope["prob_to_phredqual"](0.01/total)
        require(int(item["parallel_minimum"]) == threshold, f"threshold {i}")
        require(int(item["meets_minimum"]) == (int(quality)>=threshold), f"minimum {i}")
        require(int(item["below_local"]) == int(below), f"local {i}")
        pruned += int(item["source_trials"]) < int(item["trials"])
        if not int(item["edge_trials"]) and item["full_p"]!="NA":
            expected = exact_tail(expanded[i], k)
            independent.append(abs(float(item["full_p"])/expected-1))
    require(max(errors)<2e-11 and max(independent)<2e-12 and pruned>0,"probability differences")
    write_table(folder/"absent.tsv", header, [["u",0,"0.4","5",0,0]])
    empty = review(a,folder,"tail","absent")
    require(read_table(empty/"tails.tsv")[0]["full_p"] == "NA", "zero observations")
    write_table(folder/"bad.tsv", header, [items[0], items[0]])
    review(a,folder,"tail","bad",2)
    review(a,folder,"tail","missing",3)
    return dict(untested=1, numerical_source_cases=len(rows), pruned=pruned, independent=len(independent),
                maximum_source_error=max(errors), maximum_relative_error=max(independent))

def independent_panel(a,b,c,d):
    if not (a+b) or not (c+d) or not b:
        return 0
    if b*c >= d*a:
        return 1
    support = range(max(0,b-c), min(a+b,b+d)+1)
    ways = comb(a+b,b)*comb(c+d,d)
    weights = [comb(a+b,x)*comb(c+d,b+d-x) for x in support]
    return sum(x for x in weights if x*10000000<=ways*10000001)/sum(weights)


def panel_checks(a, folder, data):
    cases = [(0,0,18,3),(139,1,0,0),(10,0,4,2),(0,2,0,5),(8,2,4,1),
             (11,3,1,9),(100,1,1,100),(140,1,40,72),(1,1,1,2),(20,17,19,4)]
    rng = random.Random(19)
    cases += [(rng.randint(1,600),rng.randrange(24),rng.randint(1,99),rng.randint(0,45))
              for _ in range(230)]
    header = "sample_id event_id status fraction ref_fwd ref_rev alt_fwd alt_rev panel_ref panel_alt fp_fwd fp_rev"
    counts, items = [], []
    for i,(u,v,w,z) in enumerate(cases):
        parts = [w//2,w-w//2,z//2,z-z//2]
        counts.append([u,v]+parts)
        items.append(["x",f"e{i}","PASS" if i%2 else "FILTERED",.123,*parts,u,v,i%3,1])
    write_table(folder/"panel.tsv",header,items)
    rows = read_table(review(a,folder,"panel","panel")/"panel.tsv")
    write_table(folder/"controls.tsv","u v w x y z",counts)
    r = 'df <- cbind(i=1,j=1,k=1,l=1,read.delim("controls.tsv"))\n'
    r += cut(data["workflow.wdl"], (2304,2320))
    r += 'writeLines(sprintf("%.17g",df$fisher.exact.pval),"r.txt")\n'
    (folder/"control.R").write_text(r)
    invoke([a.rscript,"--vanilla","control.R"],folder)
    values = list(map(float,(folder/"r.txt").read_text().splitlines()))
    require(len(cases)==len(values)==len(rows),"panel comparison length")
    errors, rel, rules = [], [], {}
    for case, item, p, source in zip(cases,rows,values,items):
        ref = independent_panel(*case)
        got = float(item["panel_p_double"])
        single = struct.unpack("f",struct.pack("f",p))[0]
        errors.extend([abs(p-got), abs(ref-got)])
        if ref:
            rel.append(abs(got/ref-1))
        require(single==float(item["pon_pvalue_Lofreq"]), "panel float")
        require(int(item["within_panel_limit"])==(single<=2.114164905e-6), "panel limit")
        require([int(item[k]) for k in ("gt_AD_ref_Lofreq","gt_AD_alt_Lofreq")]==list(case[2:]),"count sums")
        require(float(item["gt_AF_Lofreq"])==.123 and item["status_Lofreq"]==source[2],"fraction or status")
        require([int(item[k]) for k in ("AltFwd_Lofreq","AltRev_Lofreq")]==source[-2:],"direction counts")
        rule = item["panel_rule"]
        rules[rule]=rules.get(rule,0)+1
    require(max(errors)<1e-12 and max(rel)<2e-12 and len(rules)==5, "panel numerical agreement")
    return dict(cases=len(values), rules=rules, maximum_absolute_error=max(errors),
                maximum_relative_error=max(rel))


HEADERS = {
    "parp_carbo_df.minimum.tsv": "a5fc30a030cfe5a789b0a633ab4af6e3bcabbc3470a85c31488b21b0e63f8d18",
    "timepoints.minimum.csv": "2551299b7a0430d1dd6a2dd0f6f6dfe01da415cf442bae3202ca11f4f260934a"
}


def confirm_scope(source):
    for name, digest in HEADERS.items():
        p = source / (name+".header")
        if p.is_file():
            header = p.read_bytes()
        else:
            with urlopen(PUBLISHED+name,timeout=60) as f:
                header = f.readline(4096)
        require(sha256(header).hexdigest()==digest and b"lofreq" not in header.lower(),
                "Recheck available caller-specific evidence in "+name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","jar","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default=shutil.which("Rscript") or
                        ("C:/Program Files/R/R-4.6.1/bin/Rscript.exe" if os.name=="nt" else "Rscript"))
    parser.add_argument("--cc",default="C:/cygwin64/bin/gcc.exe" if os.name=="nt" else "gcc")
    opts=parser.parse_args()
    opts.jar=opts.jar.resolve()
    data=read_sources(opts.source)
    confirm_scope(opts.source)
    report=dict(scope="Synthetic numerical comparisons, two R019 summary headers. No study caller scores.",
                jar_sha256=sha256(opts.jar.read_bytes()).hexdigest(),
                upstream_sha256={k:v[1] for k,v in PINS.items()}, header_sha256=HEADERS)
    with TemporaryDirectory() as d:
        folder=Path(d).resolve()
        report["tails"]=probability_checks(opts,folder,data)
        report["panel"]=panel_checks(opts,folder,data)
    with opts.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
