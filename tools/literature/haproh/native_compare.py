"""Compare packaged native hapROH inference with measured original chromosome posteriors and segments."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def vector(path, cast=float):
    with path.open() as stream:
        return [cast(row) for row in stream]


def intervals(path):
    with path.open() as stream:
        rows = csv.DictReader(stream)
        return [(int(r["Start"]), int(r["End"]), float(r["StartM"]), float(r["EndM"]),
                 int(r["length"]), float(r["lengthM"]), r["iid"], r["ch"],
                 int(r["StartPosGRCh37"]), int(r["EndPosGRCh37"])) for r in rows]


def comparison(dest, source):
    post = vector(dest / "posterior0.csv")
    oracle = vector(source / "posterior0.csv")
    assert post and len(post) == len(oracle)
    assert vector(dest / "pos.csv", int) == vector(source / "pos.csv", int)
    assert vector(dest / "map.csv") == vector(source / "map.csv")
    maximum = max(abs(v-w) for v,w in zip(post,oracle))
    assert maximum <= 1.000001e-6, maximum
    actual, expected = intervals(dest / "roh.csv"), intervals(source / "roh.csv")
    assert len(actual) == len(expected)
    for a,b in zip(actual,expected):
        assert a[:2] == b[:2] and a[4] == b[4] and a[6:] == b[6:]
        assert max(abs(a[i]-b[i]) for i in (2,3,5)) < 1e-12
    return dict(markers=len(post), blocks=len(actual), max_abs_saved_posterior=maximum,
                identical_saved_values=sum(v==w for v,w in zip(post,oracle)),
                native_posterior_sha256=digest(dest/"posterior0.csv"), original_posterior_sha256=digest(source/"posterior0.csv"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","original","reference","out"):
        parser.add_argument("--"+opt,required=True,type=Path)
    parser.add_argument("--case",choices=["seeded","unseeded","vignette"],required=True)
    args=parser.parse_args()
    case=args.case
    iid,ch,nref,seed = {"seeded":("I1178",20,64,19),"unseeded":("I0644",22,64,None),"vignette":("I1178",20,2504,19)}[case]
    source=args.original/"direct"/case/iid/f"chr{ch}"
    args.out.mkdir(parents=True,exist_ok=False)
    results={}
    for kind in ("panel","eigenstrat"):
        dest=args.out/kind
        cmd=["java","-Xmx6g","-jar",str(args.jar),"haproh","infer","--iid",iid,"--chrom",str(ch),"--out",str(dest)]
        if kind=="panel":
            cmd.extend(["--panel",str(args.original/"bridges"/case/"panel.tsv.gz")])
        else:
            cmd.extend(["--target",str(args.original/"targets/Levant_ChL"),"--reference",str(args.reference/f"chr{ch}.hdf5"),
                        "--meta",str(args.reference/"meta_df_all.csv"),"--n-ref",str(nref)])
            cmd.extend(["--random-allele","false"] if seed is None else ["--seed",str(seed)])
        with (args.out/(kind+".log")).open("x") as log:
            subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        results[kind]=comparison(dest,source)
    report={"case":case,"jar_sha256":digest(args.jar),"reference_samples":nref,"results":results}
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report),flush=True)


if __name__=="__main__":
    main()
