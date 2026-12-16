# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare ordered UKB exclusions and kept IDs against the original ukbtools function."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tarfile
import urllib.request

URL = "https://cran.r-project.org/src/contrib/Archive/ukbtools/ukbtools_0.11.3.tar.gz"
ARCHIVE = "031def0cc9e7959173fc016a4c81cf0146eef7248652255009e8e861af4fb7c8"
SOURCE = "edd70e9ca6158c2b03d4eadc421724a34e94fe61425982e886881fafb57d1006"
R = Path(__file__).resolve().with_name("reference.R")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fixture(name, ids, edges, cutoff=.0884, reverse=False):
    path = args.work / name
    path.mkdir()
    (path / "samples.tsv").write_text("eid\n" + "".join(f"{eid}\n" for eid in ids))
    (path / "cutoff.txt").write_text(f"{cutoff}\n")
    with (path / "pairs.txt").open("w") as out:
        print("ID2 ID1" if reverse else "ID1 ID2", "HetHet IBS0 Kinship", file=out)
        for a,b,k in edges:
            print(b if reverse else a,a if reverse else b,0,0,k,file=out)
    return path


def run(path, name="pruned", code=0, extra=()):
    root = path / name
    ids = path / ("absent" if code == 3 else "samples.tsv")
    cmd = [args.java, "-jar", args.jar, "ukbtools", "prune", "--out", root,
           "--samples", ids, "--pairs", path / "pairs.txt", *extra, "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=args.work, timeout=180, capture_output=True, text=True)
    assert p.returncode == code, (name, p.stderr)
    assert json.loads((root / "analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in p.stderr
        assert not list(root.glob("*.tsv")) and (root / "WARNINGS.md").is_file()
        return
    assert "WARNING" in p.stderr
    for file, ref in [("removed","excluded"),("kept","kept")]:
        got = (root / (file + ".tsv")).read_text().splitlines()
        want = (path / (ref + ".R.txt")).read_text().splitlines()
        assert got == ["eid", *want], (path, file, got[:12], want[:12])
    with (root / "summary.tsv").open() as stream:
        row, = csv.DictReader(stream,delimiter="\t")
    assert int(row["used_pairs"]) == int((path / "edges.R.txt").read_text())
    with (root / "decisions.tsv").open() as stream:
        choices = list(csv.DictReader(stream,delimiter="\t"))
    assert [d["eid"] for d in choices] == (path / "excluded.R.txt").read_text().splitlines()
    assert int(row["removed"]) == len(choices)
    assert int(row["kept"]) + len(choices) == int(row["eligible"])
    return dict(summary=row, removed_sha256=digest(root / "removed.tsv"),
                kept_sha256=digest(root / "kept.tsv"), decisions_sha256=digest(root / "decisions.tsv"))


def main():
    global args
    if not __debug__:
        raise SystemExit("Run without -O to enable comparisons.")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","rscript","work","receipt","archive"):
        parser.add_argument("--" + key,type=lambda v: Path(v).resolve(),required=key != "archive")
    args = parser.parse_args()
    args.work.mkdir(parents=True)
    assert not args.receipt.exists()
    archive = args.archive or args.work / "ukbtools_0.11.3.tar.gz"
    if not args.archive:
        with urllib.request.urlopen(URL,timeout=90) as response:
            archive.write_bytes(response.read())
    assert digest(archive) == ARCHIVE, "Wrong CRAN archive"
    source = args.work / "genetics_qc.R"
    with tarfile.open(archive) as tar:
        source.write_bytes(tar.extractfile("ukbtools/R/genetics_qc.R").read())
    assert digest(source) == SOURCE, "Wrong R function source"
    rng = random.Random(41639462)
    names = [f"{i:05d}" for i in range(170)]
    mixed = [(*rng.sample(names,2),rng.choice([.02,.0884,.08845,.1,.19,.22,.5])) for _ in range(320)]
    triangle = [("x","z",.3),("z","y",.4),("y","x",.2)]
    cases = [
        fixture("mixed",names[:150],mixed),
        fixture("shuffled",names[:150],rng.sample(mixed,len(mixed))),
        fixture("triangle","xyz",triangle),
        fixture("columns","xyz",triangle,reverse=True),
        fixture("custom","xyz",triangle,cutoff=.3),
        fixture("isolated","ab",[]),
        fixture("repeated","abcd",[("a","b",.18),("a","b",.2),("c","c",.15)]),
        fixture("overlap",["001","1","2","3","4"],[("001",1,.0884),(1,2,.08840001),
                (2,3,"NA"),(3,4,-.02),(8,2,.1)]),
        fixture("mutable",range(1,47),[(a,b,.12) for a,b in [(30,10),(20,40),(30,41),
                (30,42),(10,44),(10,45),(10,46),(20,43)]]),
        fixture("columns2",names[:150],mixed,reverse=True),
        fixture("pairs",names,[(a,b,.15) for a,b in zip(names[::2],names[1::2])])]
    subprocess.run([args.rscript,"--vanilla",R,source,*cases],cwd=args.work,check=True,timeout=300)
    results = {}
    for path in cases:
        extra = ("--cutoff","0.3") if path.name == "custom" else ()
        results[path.name] = run(path,extra=extra)
    run(cases[0],"missing",3)
    run(cases[0],"invalid",2,("--cutoff","NaN"))
    receipt = dict(jar_sha256=digest(args.jar), verifier_sha256=digest(Path(__file__)),
                   reference_sha256=digest(R),synthetic=True, url=URL, archive_sha256=ARCHIVE,
                   source_sha256=SOURCE, versions=(args.work / "versions.txt").read_text().splitlines(),
                   tool="ukbtools 0.11.3 ukb_gen_samples_to_remove",cases=results, exits=[0,2,3])
    with args.receipt.open("x") as stream:
        print(json.dumps(receipt,indent=2),file=stream)
    print("Exact ordered removals, retained IDs and eligible edge counts matched in",len(results),"cases.")
    print(receipt["versions"])


if __name__ == "__main__":
    main()
