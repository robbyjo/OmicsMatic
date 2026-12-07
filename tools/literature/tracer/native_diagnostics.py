#!/usr/bin/env python3
"""Check supported numerical and diagnostic edge cases through the packaged Tracer CLI."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", required=True, type=Path)
    ap.add_argument("--sha256", required=True)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--record", required=True, type=Path)
    args = ap.parse_args()
    jar = args.jar.resolve()
    assert sha(jar) == args.sha256
    work = args.work.resolve()
    work.mkdir(exist_ok=False, parents=True)
    sources = {}
    cases = []

    def source(name, data, compress=False):
        p = work / name
        payload = data.encode("utf8")
        p.write_bytes(gzip.compress(payload, mtime=0) if compress else payload)
        sources[p] = sha(p)
        return p

    one = source("one.log.gz", "state\tx\tlabel\tflat\tmissing\n" +
                 "".join(f"{i*10}\t{x}.0\t{label}\t7\t{missing}\n"
                         for i, (x,label,missing) in enumerate(zip([2,4,6,8,10], "BACCB", ["NaN","4","3","2","1"]))), True)
    two = source("two.log", "state\tx\tlabel\tflat\tmissing\n" +
                 "".join(f"{i*10}\t{x}.0\t{label}\t7\t{missing}\n"
                         for i, (x,label,missing) in enumerate(zip([10,9,8,7,6], "CABBC", ["NaN","4","3","2","1"]))))
    manifest = source("inputs.txt", "one.log.gz\ntwo.log\n")
    selection = source("parameters.txt", "x\nmissing\n")

    def check(name, exit_code, *flags):
        out = work/name
        p = subprocess.run(["java","-jar",str(jar),"tracer","summarize",*map(str,flags),"--out",str(out)],
                           capture_output=True,text=True,timeout=60)
        assert p.returncode == exit_code, (p.returncode, p.stderr)
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == exit_code
        assert (out/"summary.tsv").exists() == (exit_code == 0)
        cases.append({"case":name,"exit_code":exit_code,"passed":True})
        return out

    def table(path):
        with path.open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    a = check("defaults", 0, "--log", one, "--ess-threshold",3)
    rows = {r["parameter"]:r for r in table(a/"summary.tsv")}
    assert abs(float(rows["x"]["ess"])-3) < 1e-12
    assert abs(float(rows["x"]["act"])-50/3) < 1e-12 and float(rows["x"]["hpd50_high"]) == 6
    assert rows["label"]["mode"] == "B" and rows["label"]["mode_count"] == "2"
    assert rows["flat"]["status"] == "constant" and rows["flat"]["ess"] == "NA"
    assert rows["missing"]["status"] == "nonfinite-input" and rows["missing"]["mean"] == "NA"
    b = check("explicit-burn",0,"--log",one,"--burnin-states",19,"--parameters",selection)
    assert table(b/"chains.tsv")[0]["discarded"] == "1"
    assert len(table(b/"summary.tsv")) == 2 and table(b/"summary.tsv")[1]["status"] == "ok"
    c = check("combined",0,"--logs",manifest)
    pool = [r for r in table(c/"summary.tsv") if r["chain"] == "combined"]
    assert {r["parameter"] for r in pool} == {"x","flat","missing"}
    assert float(next(r for r in pool if r["parameter"]=="x")["mean"]) == 7
    assert "codebooks differ" in (c/"WARNINGS.md").read_text()
    copy = work/"renamed-copy.log.gz"
    copy.write_bytes(one.read_bytes())
    sources[copy] = sha(copy)
    copies = source("copies.txt","one.log.gz\nrenamed-copy.log.gz\n")
    replay = check("copied-input",0,"--logs",copies)
    assert "byte-identical" in (replay/"WARNINGS.md").read_text()
    pooled_x = next(r for r in table(replay/"summary.tsv") if r["chain"]=="combined" and r["parameter"]=="x")
    assert pooled_x["n"] == "10" and float(pooled_x["mean"]) == 6
    missing = check("missing",3,"--log",work/"unavailable")
    assert "SKIP3" in (missing/"WARNINGS.md").read_text()
    check("excess-burn",2,"--log",one,"--burnin-states",5000)
    gap = source("bad.log","state\tx\n0\t0.1\n2\t0.2\n4\t0.3\n9\t0.4\n")
    check("irregular",2,"--log",gap)
    duplicates = source("repeated.txt","one.log.gz\none.log.gz\n")
    check("duplicated-chain",2,"--logs",duplicates)
    marker = work/"preexisting"
    marker.mkdir()
    (marker/"keep").write_text("keep")
    done = subprocess.run(["java","-jar",str(jar),"tracer","summarize","--log",str(one),"--out",str(marker)],
                           capture_output=True, timeout=60)
    assert done.returncode == 2 and [p.name for p in marker.iterdir()] == ["keep"]
    cases.append({"case":"preexisting-output","exit_code":2,"passed":True})
    assert all(sha(p) == expected for p,expected in sources.items()) and sha(jar) == args.sha256
    args.record.write_text(json.dumps({"status":"PASS","producer_sha256":args.sha256,
        "inputs":"Anonymous method-control scalar and category logs","original_reference":"Tracer 1.7.2",
        "cases":cases,"complete_scalar_ess":float(rows["x"]["ess"]),"complete_scalar_act":float(rows["x"]["act"]),
        "combined_conflicting_category_omitted":True,"nonfinite_samples_retained_and_flagged":True,
        "constant_ess_unavailable":True,"separately_named_identical_chain_warning_verified":True,"all_source_hashes_unchanged":True}, indent=2)+"\n")


if __name__ == "__main__":
    main()
