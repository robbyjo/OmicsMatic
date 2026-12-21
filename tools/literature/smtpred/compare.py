"""Run the executable JAR against prepared and independently fitted original SMTpred controls."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from prepare import CASES, LDSC, PINS, sha


def check_file(expected, actual, keys, header):
    n = 0
    error = 0.0
    with expected.open() as a, actual.open() as b:
        if header:
            assert next(a).split() == next(b).split(), (expected,actual)
        for left, right in zip(a, b, strict=True):
            n += 1
            x, y = left.split(), right.split()
            assert len(x) == len(y) > keys and x[:keys] == y[:keys], (expected, n, left, right)
            for i in range(keys, len(x)):
                v, w = float(x[i]), float(y[i])
                assert math.isfinite(v) and math.isfinite(w)
                # Python 2 str(float) displays about twelve significant digits.
                assert math.isclose(v, w, rel_tol=1e-10, abs_tol=2e-12), (expected, n, i, v, w)
                error = max(error, abs(v-w))
    assert n
    return dict(rows=n, max_abs_error=error)


def verify(args, tmp):
    controls = args.controls
    for p, h in json.loads((controls/"prepared.json").read_text()).items():
        assert sha(controls/p) == h, p
    for p,h in LDSC.items():
        assert sha(controls/"ldsc"/p) == h
    for x in "ABC":
        assert sha(controls/f"trait{x}.txt") == PINS[f"trait{x}.txt"]
        for group in ("OLS","SBLUP"):
            assert sha(controls/group/f"trait{x}.profile") == PINS[f"{group}-trait{x}.profile"]
    codes, results, ld = {}, {}, {}
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")

    def call(tag, op, *opts, status=0):
        d = tmp/tag
        cmd = [args.java, "-jar", args.jar, "smtpred", op, *opts, "--out", d, "--no-config","--no-log"]
        p = subprocess.run(cmd, capture_output=True, cwd=controls, env=env, timeout=2400)
        assert p.returncode == status, (tag,p.returncode,p.stderr[-900:])
        assert json.loads((d/"analysis-status.json").read_text())["exit_code"] == status
        if status:
            assert ("SKIP3" if status==3 else "FAIL2") in (d/"WARNINGS.md").read_text()
            assert not list(d.glob("multi_trait.*")) and not list(d.glob("ldsc_*"))
        codes[tag] = status
        return d

    def compare_params(d, folder):
        record = {}
        for filename in ("ldsc_h2s.txt","ldsc_ns.txt","ldsc_rgs.txt"):
            text = (d/filename).read_text()
            assert text == (controls/folder/filename).read_text(), (folder,filename,text)
            record[filename] = text.splitlines()
        return record

    settings = ["--ldsc-dir","ldsc","--snplist","eur/w_hm3.snplist",
                "--ref-ld-chr","eur/","--w-ld-chr","eur/"]
    abc = "traitA.txt,traitB.txt,traitC.txt"
    live = call("estimates","ldsc","--files",abc,"--python",args.python,*settings)
    ld["three"] = compare_params(live,"estimates")
    for tag, group in [("estimates","ABC"),("pair","AB")]:
        logs = ",".join(f"{tag}/trait{x}.log" for x in group)
        files = ",".join(f"trait{x}.txt" for x in group)
        d = call("extract-"+tag,"extract","--logs",logs,"--files",files)
        ld[tag] = compare_params(d,tag)
    assert ld["estimates"] == ld["three"]

    def compare(tag, d, beta=False):
        result = {}
        for ext, keys, header in [("weights",1,True),("variances",1,False),
                                  ("beta" if beta else "score",2,True)]:
            result[ext] = check_file(controls/f"{tag}.{ext}",d/f"multi_trait.{ext}",keys,header)
        results[tag] = result

    for tag, group, method, params, flags in CASES:
        beta = method == "beta"
        files = ",".join(f"trait{x}.txt" if beta else f"{method}/trait{x}.profile" for x in group)
        opts = []
        if "--alltraits" in flags:
            opts += ["--all-traits","true"]
        if "--blup" in flags:
            opts += ["--mode","blup","--meff",flags[flags.index("--meff")+1]]
        d = call(tag,"betas" if beta else "scores","--files",files,"--params",tmp/params if params=="estimates"
                 else tmp/"extract-pair",*opts)
        compare(tag,d,beta)
    d = call("equal","scores","--files",",".join(f"OLS/trait{x}.profile" for x in "ABC"),
             "--n","1e5,1e5,1e5","--h2","0.5,0.5,0.5","--rg","0.5,0.5,0.5")
    compare("equal",d)
    d = call("literal","scores","--files","traitA.profile,traitB.profile","--params",tmp/"extract-pair")
    assert "SCORESUM" in (d/"WARNINGS.md").read_text()
    assert (d/"multi_trait.score").read_bytes() == (tmp/"proximal/multi_trait.score").read_bytes()
    call("absent","scores","--files","missing.profile,traitB.profile","--params","pair",status=3)
    call("runtime","ldsc","--files",abc,"--python",tmp/"absent.exe",*settings,status=3)
    call("invalid","weights","--traits","traitA,traitB","--n","1,2","--h2","0.1,0.2","--rg","NaN",status=2)
    call("wrong","scores","--files","traitA.profile,traitB.profile","--params","estimates",status=2)
    return dict(status="PASS",jar_sha256=sha(args.jar),cases=results,exit_codes=codes,parameters=ld,
                literal_scoresum_matches_score=True,original_literal_rejected=True,
                oracle_sha256=sha(Path(__file__).with_name("prepare.py").resolve()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("controls","python","jar","out"):
        parser.add_argument("--"+arg, type=lambda s:Path(s).resolve(),required=True)
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    assert not args.out.exists()
    with tempfile.TemporaryDirectory() as td:
        report = verify(args,Path(td))
    with args.out.open("x") as out:
        json.dump(report,out,indent=2)
        out.write("\n")
