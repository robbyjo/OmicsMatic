"""Check Java and provider-backed R046 fits against independent OptBinning calls."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser()
    for arg in ("java","jar","work","receipt"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("Run Python with checks enabled")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    os.environ["MPLCONFIGDIR"] = str(work / "mpl")
    os.environ["TMPDIR"] = os.environ["TEMP"] = os.environ["TMP"] = str(work)
    import numpy as np
    import optbinning
    import ortools
    import sklearn
    assert optbinning.__version__ == "1.1.0"
    launch = [args.java.resolve(),"-jar",args.jar.resolve(),"optbinning","pseudotime"]
    extra = ["--no-config","--no-log"]

    def run(name, code, paths, *opts):
        dest = work/name
        cmd = [*launch,"--reference",paths[0],"--query",paths[1],"--out",dest,*opts,*extra]
        p = subprocess.run(cmd,cwd=work,capture_output=True,timeout=360)
        assert p.returncode == code, (name,p.returncode,p.stderr[-500:])
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            assert marker.encode() in p.stderr and marker in (dest/"WARNINGS.md").read_text()
            assert not any((dest/(f+".tsv")).exists() for f in ("cells","summary","intervals","grid","splits"))
        return dest

    def rows(dest, table):
        with (dest/(table+".tsv")).open(encoding="utf8",newline="") as stream:
            return list(csv.DictReader(stream,delimiter="\t"))

    rng = np.random.default_rng(6123)
    tests = {
        "skew": (rng.beta(1.42,3.7,1981)*14-4, rng.beta(3.1,1.65,1423)*.8+.2),
        "repeated": (np.repeat([0.,.125,.25,.625,.875,1.],[60,35,45,35,50,33]),
                     np.array([.5,.50000002,.5])),
        "equal": (np.linspace(0.,1.,81),np.linspace(0.,1.,99)),
        "dense": (rng.uniform(size=10015),rng.beta(2,3,8220)),
    }
    records = {}
    for case, pair in tests.items():
        paths, expected = [], {}
        scale = "minmax" if case=="skew" else "none"
        for key,raw in zip(("reference","query"),pair):
            path = work/(case+"-"+key+".tsv")
            with path.open("w",encoding="utf8",newline="") as f:
                f.write("cell\tpseudotime\n")
                for i,v in enumerate(raw):
                    f.write(f"c{i}\t{v:.17g}\n")
            paths.append(path)
            x = (raw-raw.min())/(raw.max()-raw.min()) if scale=="minmax" else raw
            model = optbinning.ContinuousOptimalBinning(name="pseudotime",dtype="numerical")
            model.fit(x,x)
            assert model.status=="OPTIMAL"
            expected[key] = (x,model.splits,model.transform(x,metric="indices").astype(int))
        results = {}
        for mode,opts in (("native",[]),("original",["--python",sys.executable])):
            dest = run(case+"-"+mode,0,paths,"--scale",scale,"--points","14",*opts)
            by_table = {f:rows(dest,f) for f in ("summary","splits","cells","intervals","grid")}
            assert len(by_table["summary"])==2
            grid = [float(r["pseudotime"]) for r in by_table["grid"]]
            np.testing.assert_allclose(grid,np.linspace(0,1,14),rtol=0,atol=1e-15)
            results[mode] = {}
            for key,(x,cuts,index) in expected.items():
                summary,splits,cells,bins = [
                    [r for r in by_table[f] if r["trajectory"]==key]
                    for f in ("summary","splits","cells","intervals")]
                assert len(summary)==1 and int(summary[0]["cells"])==len(x)
                assert int(summary[0]["splits"])==len(cuts) and int(summary[0]["intervals"])==len(cuts)+1
                np.testing.assert_array_equal([float(r["pseudotime"]) for r in splits],cuts)
                assert [r["cell"] for r in cells]==[f"c{i}" for i in range(len(x))]
                np.testing.assert_array_equal([float(r["pseudotime"]) for r in cells],x)
                np.testing.assert_array_equal([int(r["interval"]) for r in cells],index)
                np.testing.assert_array_equal([int(r["cells"]) for r in bins],np.bincount(index))
                means = np.array([float(r["mean_pseudotime"]) for r in bins])
                truth = np.array([x[index==i].mean() for i in range(len(cuts)+1)])
                np.testing.assert_allclose(means,truth,rtol=0,atol=1e-13)
                results[mode][key] = dict(cells=len(x),splits=len(cuts),intervals=len(bins),
                                         max_abs_mean_error=float(abs(means-truth).max()))
            if case=="repeated":
                assert "No splits in query" in (dest/"WARNINGS.md").read_text()
        records[case] = results

    run("unavailable",3,paths,"--python",work/"missing")
    invalid = work/"bad.tsv"
    invalid.write_text("cell\tpseudotime\nx\t1\nx\t0\n")
    run("invalid",2,[invalid,paths[1]])
    report = dict(jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),
                  upstream=dict(optbinning=optbinning.__version__,sklearn=sklearn.__version__,
                                numpy=np.__version__,ortools=ortools.__version__,python=sys.version.split()[0]),
                  tested=records,unavailable=3,invalid=2)
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print("Matched all cuts, interval assignments, means, counts and grids. SKIP3 and FAIL2 passed.")


if __name__=="__main__":
    main()
