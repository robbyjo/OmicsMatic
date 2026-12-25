"""Local integration check for gcta-tools fixed-contrast. Python 3.11+, no network."""
import argparse
import csv
import hashlib
import json
import os
import math
import random
import struct
from pathlib import Path
import shutil
import subprocess
import sys
from study import study, PINS

GCTA = "0e14938080cc1353d6c5391819a4f9782737892c69e40c4beb67829e044344b3"
SOURCE = "6. Prediction.R"
PREDICTION = "5ec919687f26332c40abfa7d63db02009e4a1136c783dfa7ec73cfe7cb1600e7"

def fixture(folder,seed=42023,groups=76):
    folder.mkdir()
    rng=random.Random(seed)
    files={k:[] for k in ["pheno","qcovar","covar","ancestry","design"]}
    files["ancestry"].append("Fam_ID\tn_sib\tANC1")
    files["design"].append("id\ty\tmean\tage\twithin\tbetween\tgroupB")
    members=[]
    for fam in range(groups):
        size=2+fam%4
        base=rng.uniform(.18,.82)
        family=rng.gauss(0,.75)
        load=rng.gauss(0,1.2)
        sample=[(base+rng.uniform(-.12,.12),rng.uniform(-.86,.86)) for _ in range(size)]
        mid=sum(x for x,u in sample)/size
        for x,u in sample:
            label=f"f{fam} i{len(members)+1}"
            age=rng.uniform(-1,1)
            group=rng.randint(0,1)
            y=(2+age*.7+1.7*x-1.1*mid+.45*group+family+load*u
               +rng.gauss(0,1.2)*math.sqrt(1-u*u)+rng.gauss(0,.8))
            files["pheno"].append(f"{label} {y:.12g}")
            files["covar"].append(f"{label} {'B' if group else 'A'}")
            files["qcovar"].append(f"{label} {age:.12g} {x:.12g} {mid:.12g}")
            files["ancestry"].append(f"f{fam}\t{size}\t{x:.12g}")
            files["design"].append(f"i{len(members)+1}\t{y:.12g}\t1\t{age:.12g}\t{x:.12g}\t{mid:.12g}\t{group}")
            members.append((fam,label,u))
    for k,v in files.items():
        (folder/k).write_text("\n".join(v)+"\n",encoding="ascii",newline="\n")
    for model in ["ibd","family"]:
        (folder/(model+".grm.id")).write_text("".join(label+"\n" for _,label,_ in members),encoding="ascii",newline="\n")
        matrix=bytearray()
        for i,(g,_,u) in enumerate(members):
            for j,(h,_,v) in enumerate(members[:i+1]):
                a=1 if i==j else 0 if g!=h else 1 if model=="family" else u*v
                matrix.extend(struct.pack("<f",a))
        (folder/(model+".grm.bin")).write_bytes(matrix)
        (folder/(model+".grm.N.bin")).write_bytes(struct.pack("<f",1000)*(len(matrix)//4))
    (folder/"mgrm").write_text("ibd\nfamily\n",encoding="ascii",newline="\n")
    (folder/"terms.tsv").write_text("source\tterm\nmean\tmean\nX_2\tage\nX_3\twithin\nX_4\tbetween\nX_5\tgroupB\n",encoding="ascii",newline="\n")



def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(file, fields, rows):
    with file.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def compare(actual, expected, keys, columns, tol=1e-9):
    require(len(actual) == len(expected) == len(keys) > 0, "wrong row count")
    worst = {}
    for a, e, (field, key) in zip(actual, expected, keys):
        require((field is None or a[field] == e[field] == key), "unexpected order or labels")
        for c in columns:
            diff = abs(float(a[c])-float(e[c]))
            require(math.isfinite(diff) and diff <= tol, f"{key} {c} discrepancy {diff} exceeds {tol}")
            worst[c] = max(diff, worst.get(c, 0))
    return worst


def check(args):
    jar, src, d = args.jar.resolve(), args.sources.resolve(), args.out.resolve()
    exe = args.gcta.resolve()
    java, r = shutil.which(args.java), shutil.which(args.rscript)
    missing = [str(p) for p in [jar, exe, src/SOURCE, *[src/name for name in PINS]] if not p.is_file()]
    if not java or not r or missing:
        raise FileNotFoundError("Supply Java, Rscript, lme4 and all pinned files. Missing files " + str(missing))
    if sha(exe) != GCTA:
        raise FileNotFoundError("Supply the tested Windows GCTA 1.95.1 executable")
    require(sha(src/SOURCE) == PREDICTION, "Restore the original pinned prediction script")
    d.mkdir(parents=True)
    a = study(src, d)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", LC_ALL="C")

    def invoke(folder, cmd):
        p = subprocess.run(cmd, cwd=folder, env=env, timeout=180)
        if p.returncode == 3:
            raise FileNotFoundError("See dependency warning above. Restore the runtime and use a fresh output folder")
        p.check_returncode()

    def cli(folder, name, fmt, data, *opts):
        invoke(folder, [java, "-jar", jar, "gcta-tools", "fixed-contrast", "--format", fmt,
                        "--input", data, *opts, "--out", name])
        return read(folder/name/"results.tsv")

    points = a.pop("point_estimates")
    write(d/"points.tsv", ["id","beta_within","beta_between","mean_size","lambda"],
          [(x["figure_row"],x["beta_within"],x["beta_between"],a["mean_size"],a["lambda"][x["panel"]])
           for x in points])
    rows = cli(d, "points", "points", "points.tsv")
    check_points = compare(rows, [dict(id=str(x["figure_row"]), estimate=x["estimate"]) for x in points],
                           [("id",str(i)) for i in range(2,47)], ["estimate"], 1e-12)
    a["java_point_check"] = check_points
    require(all("se" not in x for x in rows) and a["max_abs_t2d"] < .004 and
            a["max_abs_other_42"] < .00037, "Unexpected point estimates")
    primary = cli(d, "s4", "family", "family.tsv")
    other = read(d/"family.tsv")
    for x in other:
        u = a["uncertainty"][x["id"]]
        for w in ["within","between"]:
            x["se_"+w] = math.sqrt(u["s10_var_"+w])
    write(d/"diagonal.tsv", list(other[0]), [list(x.values()) for x in other])
    alt = cli(d, "s10", "family", "diagonal.tsv")
    a["java_family"] = {}
    for tag, obs, key in [("s4",primary,"se_using_s4"),("s10",alt,"se_using_s10_diagonal")]:
        target = [dict(id=x["panel"],estimate=x["estimate"],se=a["uncertainty"][x["panel"]][key])
                  for x in points if x["trait"]=="T2D#"]
        compare(obs, target, [("id",x["id"]) for x in target], ["estimate","se"], 1e-12)
        a["java_family"][tag] = {x["id"]:{k:float(x[k]) for k in ["estimate","se","cross_term"]} for x in obs}

    c = d/"control"
    fixture(c)
    write(c/"pred.tsv", ["id","within","between"], [["ANC1","within","between"]])
    pair = ["--terms","terms.tsv","--predictions","pred.tsv","--families","ancestry"]
    direct = cli(c, "upstream", "reml", "pheno", "--gcta", exe, "--qcovar", "qcovar",
                 "--covar", "covar", "--mgrm", "mgrm", *pair)
    log = ["upstream/result.log","--hsq","upstream/result.hsq"]
    cli(c, "imported", "log", *log, *pair)
    for name in ["effects.tsv","covariance.tsv","results.tsv"]:
        require(sha(c/"upstream"/name)==sha(c/"imported"/name), f"Reimport mismatch for {name}")
    code = Path(__file__).resolve().with_name("check.R")
    invoke(c, [r, "--vanilla", code, src/SOURCE])
    prediction = read(c/"expected.tsv")
    profile = compare(direct, prediction, [(None,"ANC1")], ["mean_size","lambda","c","estimate","se"], 1e-6)
    plan = ["--contrasts","contrasts.tsv"]
    terms = ["mean","age","within","between","groupB"]
    logged = cli(c, "log-wald", "log", *log, "--terms", "terms.tsv", *plan)
    gls = cli(c, "gls", "gls", "design", "--covariance", "V.tsv", *plan)
    cli(c, "effects", "effects", "gls/effects.tsv", "--covariance", "gls/covariance.tsv", *plan)
    require(sha(c/"gls/results.tsv")==sha(c/"effects/results.tsv"), "GLS round trip failed")
    keys = [("term",x) for x in terms]
    fit = read(c/"gls/effects.tsv")
    coeff = compare(fit, read(c/"fit.tsv"), keys, ["beta","se"])
    matrix = compare(read(c/"gls/covariance.tsv"), read(c/"S.tsv"), keys, terms)
    delta = compare(fit, read(c/"upstream/effects.tsv"), keys, ["beta","se"], .001)
    wald = {name: compare(rows, read(c/(name+"-contrasts.tsv")),
                          [("id",x) for x in ("sum","difference","adjusted")],
                          ["estimate","se","variance","z","p","lower","upper"])
            for name, rows in [("log",logged),("gls",gls)]}
    vc = (c/"upstream/result.hsq").read_text().splitlines()[1:4]
    require([s.split()[0] for s in vc]==["V(G1)","V(G2)","V(e)"], "Unexpected component order")
    result = dict(study="R023", doi="10.1038/s41586-026-11039-9", aggregate=a,
                  verifier_sha256=sha(Path(__file__)), study_sha256=sha(code.with_name("study.py")),
                  r_sha256=sha(code), prediction_sha256=PREDICTION, gcta_sha256=GCTA,
                  synthetic=dict(samples=266, families=76, seed=42023, gcta="1.95.1 Windows",
                                 r=prediction[0]["R_version"], lme4=prediction[0]["version"],
                                 components={s.split()[0]:float(s.split()[1]) for s in vc},
                                 reimport_identical=True, gls_round_trip_identical=True,
                                 max_abs_profile_R=profile, max_abs_wald_R=wald, max_abs_gls_R=coeff,
                                 max_abs_gls_matrix_R=matrix, max_abs_gls_vs_gcta=delta,
                                 prediction={k:float(direct[0][k]) for k in
                                             ["lambda","mean_size","c","estimate","se","covariance","cross_term"]}))
    with (d/"RESULTS.json").open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Verified 45 aggregate point estimates, three paired sensitivity checks and the synthetic controls.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for opt in ["jar","sources","out","gcta"]:
        parser.add_argument("--"+opt, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    try:
        check(parser.parse_args())
    except FileNotFoundError as e:
        print("SKIP3.", e, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        print("FAIL2. Check files and warnings, then select a new output folder.", e, file=sys.stderr)
        sys.exit(2)
