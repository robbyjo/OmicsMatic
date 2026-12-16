# SPDX-License-Identifier: GPL-3.0-or-later
"""Check both original methods, native pivot, and failure behavior against reference.py."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))

def match(expected, actual, ids):
    head, *first = read(expected)
    other, *second = read(actual)
    assert head == other and len(first) == len(second) > 0, (actual, head[:5], other[:5], len(first), len(second))
    if ids == 4:
        first.sort(key=lambda r:r[:ids])
        second.sort(key=lambda r:r[:ids])
    greatest = 0
    for a,b in zip(first, second, strict=True):
        assert a[:ids] == b[:ids] and len(a) == len(b) == len(head), (actual, a[:ids], b[:ids])
        for x,y in zip(a[ids:], b[ids:], strict=True):
            x, y = float(x), float(y)
            assert math.isclose(x, y, rel_tol=1e-7, abs_tol=1e-8), (actual, a[:ids], x, y)
            greatest = max(abs(x-y), greatest)
    return dict(rows=len(first), values=len(first)*(len(head)-ids), max_absolute_error=greatest)

def compare(ref, work):
    got = read(work/"infer"/"cells.tsv")
    assert [r[0] for r in got] == [r[0] for r in read(ref/"cells.tsv")]
    assert len(got)-1 == 568
    results = {"sampled_cells":len(got)-1}
    for mode, name, ids in [("infer","interactions",4),("infer","matrix",1),
                            ("programs","matrix",1),("programs","errors",1),
                            ("programs","factor_scores",1),("programs","factor_loadings",1)]:
        results[mode + "_" + name] = match(ref/(name+".tsv"), work/mode/(name+".tsv"), ids)
    rank = int((work/"programs"/"rank.txt").read_text(encoding="utf8").strip())
    assert rank == len(read(ref/"factor_scores.tsv")[0])-1
    results["selected_rank"] = rank
    results["versions"] = dict(read(work/"infer"/"versions.tsv")[1:] + read(work/"programs"/"versions.tsv")[1:])
    results["convergence_warning"] = "1000 iterations" in (work/"programs"/"WARNINGS.md").read_text(encoding="utf8")
    return results

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser()
    for key in ("java","jar","python","fixture","work","receipt"):
        p.add_argument("--" + key, required=True, type=Path)
    p.add_argument("--classes",type=Path,help="Optional pilot classes with org.jlinalg.cli.Pilot")
    args = p.parse_args()
    ref, work = args.fixture.resolve(), args.work.resolve()
    work.mkdir()
    env = dict(os.environ, NUMBA_CACHE_DIR=str(ref/"numba"), MPLCONFIGDIR=str(ref/"mpl"))
    cmd = [args.java.resolve()]
    if args.classes:
        cmd.extend(["-cp",str(args.classes.resolve())+os.pathsep+str(args.jar.resolve()), "org.jlinalg.cli.Pilot"])
    else:
        cmd.extend(["-jar",args.jar.resolve(),"liana-plus"])
    def check(name, code, *options):
        out = work/name
        extra = [] if args.classes else ["--no-log","--no-config"]
        proc = subprocess.run([*cmd,*options,"--out",out,*extra],cwd=work,capture_output=True,env=env,timeout=1200)
        assert proc.returncode == code, (name,proc.stdout[-700:],proc.stderr[-700:])
        assert json.loads((out/"analysis-status.json").read_text(encoding="utf8"))["exit_code"] == code
        if code:
            assert (b"SKIP3" if code == 3 else b"FAIL2") in proc.stderr
            assert not any((out/f).exists() for f in ("matrix.tsv","interactions.tsv","factor_scores.tsv"))
    check("infer",0,"infer","--python",args.python.absolute(),"--h5ad",ref/"counts.h5ad")
    check("programs",0,"programs","--python",args.python.absolute(),"--interactions",work/"infer"/"interactions.tsv")
    check("absent",3,"infer","--python",work/"missing.exe","--h5ad",ref/"counts.h5ad")
    malformed = work/"bad.tsv"
    lines = (ref/"interactions.tsv").read_text(encoding="utf8").splitlines()
    malformed.write_text("\n".join([lines[0],lines[1],lines[1]])+"\n",encoding="utf8")
    check("duplicate",2,"matrix","--interactions",malformed)
    result = compare(ref,work)
    result.update(jar_sha256=sha(args.jar), pilot=bool(args.classes), verifier_sha256=sha(Path(__file__)), reference_sha256=sha(Path(__file__).with_name("reference.py")),
                  fixture_sha256=sha(ref/"counts.h5ad"), missing=3, malformed=2)
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(json.dumps(result))

if __name__ == "__main__":
    main()
