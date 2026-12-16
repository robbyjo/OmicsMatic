# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the published IBDverse external-colocalization assignments on a packaged JAR."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

COMMIT = "da2d09ca13e3c468807719877d899327518b0522"
REPO = "https://raw.githubusercontent.com/andersonlab/IBDVerse-sc-eQTL-code/" + COMMIT + "/"
R = Path(__file__).resolve().with_name("reference.R")
TABLE = "all_otg_ibd_colocs.txt"
SHA = {
    TABLE: "23d503efbee735d14c606118e678cc852cd4a03acc28a93eb76bb126a49fd0bc",
    "CD_regions.txt": "5ddfc68096e08636611bd1eb29b7d3c471c9c52a46b5b1ac28e3414f26fdfc83",
    "IBD_regions.txt": "e473d52ba63f8d93490919a73ae1890c646887281b6228e47514793bfd924e7e",
    "UC_regions.txt": "90461efabde9a31cd6e66001085031d6506503c414272379f5f2e3fb1728c69c",
    "helper_functions.R": "b73230f82782c837843fe19d176d238bfc8e28a8c74e8ed2a676be0eb904d1fd",
    "read_colocs.R": "e5248b356df31eed3597280e0541781bce3116bc3ae2dacda6ef1b09eea952ae",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stage():
    data = args.work / "release" / "data"
    data.mkdir(parents=True)
    for name, digest in SHA.items():
        dest = (args.work if name.endswith(".R") else data) / name
        group = "qtl_plot/" if name.endswith(".R") else "data/"
        if args.source:
            dest.write_bytes((args.source / name).read_bytes())
        else:
            with urlopen(REPO + group + name, timeout=90) as response:
                dest.write_bytes(response.read())
        assert sha(dest) == digest, name
    return data


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def synthetic(data):
    # Explicitly cover overlapping regions, inclusive boundaries, the H4 cutoff and ties.
    folder = args.work / "boundary" / "data"
    folder.mkdir(parents=True)
    sample = read(data / TABLE)[0]
    def record(pos, h4, gene):
        return dict(sample, Lead_variant=f"1_{pos}_T_C", H4=str(h4),
                    Gene_symbol=f"ENSG{gene:011d}", Molecular_trait=f"gene{gene}")
    write(folder / TABLE, [record(100,.75,1),record(150,.92,2),record(175,.88,3),
                           record(200,.92,4),record(250,.77,5),record(251,.95,6)])
    for name in ["IBD","CD","UC"]:
        rows = [dict(chr=1, pos=pos, loci_ID=i, Signal=1, Phenotype=name, start=lo, end=hi, size=hi-lo)
                for i,(pos,lo,hi) in enumerate([(120,100,200),(180,100,250),(225,200,250)],1)]
        write(folder / (name + "_regions.txt"), rows)


def run(name, *options, expected=0):
    root = args.work / name
    cmd = [args.java, "-jar", args.jar, "otargen", *options, "--out", root, "--no-log", "--no-config"]
    p = subprocess.run(cmd, cwd=args.work, timeout=360, capture_output=True, text=True)
    assert p.returncode == expected, (name, p.returncode, p.stderr)
    assert json.loads((root / "analysis-status.json").read_text())["exit_code"] == expected
    if expected:
        assert ("SKIP3" if expected == 3 else "FAIL2") in p.stderr
        assert not list(root.glob("*.tsv"))
        assert (root / "WARNINGS.md").is_file()
    return root


def compare(label, observed, expected):
    assert len(observed) == len(expected), (label, len(observed), len(expected))
    for i, (a,b) in enumerate(zip(observed,expected),1):
        assert a.keys() == b.keys(), (label, a.keys(), b.keys())
        for k,v in b.items():
            if k in {"h4","start","end","distance","loci_ID","Signal"}:
                assert float(a[k]) == float(v), (label,i,k,a[k],v)
            else:
                assert a[k] == v, (label,i,k,a[k],v)


def check(ref, output):
    original = read(ref / "data" / TABLE)
    mapped = read(ref / "mapped.tsv")
    by_key = {(x["input_row"],x["loci_ID"],x["Signal"],x["start"],x["end"]): x for x in mapped}
    assert len(by_key) == len(mapped)
    top = [by_key[(x["input_row"],x["loci_ID"],x["Signal"],x["start"],x["end"])]
           for x in read(ref / "top.tsv")]
    hits = [x for x in mapped if x["passes"] == "true"]
    mapped_ids = {int(x["input_row"]) for x in mapped}
    missed = []
    for i,row in enumerate(original,1):
        if i not in mapped_ids:
            trait = row["Trait_reported"]
            region = "UC" if "Ulcerative" in trait else "CD" if "Crohn" in trait else "IBD"
            missed.append(dict(input_row=str(i),study=row["Study"],lead_variant=row["Lead_variant"],
                               region_file=region))
    checks = dict(mapped=mapped, top=top, hits=hits, unmapped=missed,
                  nearest=[x for x in hits if x["nearest"] == "true"])
    for key, table in checks.items():
        compare(key, read(output / (key + ".tsv")), table)
    genes = (ref / "genes.txt").read_text().splitlines()
    assert [x["ensembl_id"] for x in read(output / "genes.tsv")] == genes
    sizes = {k:len(v) for k,v in checks.items()}
    return dict(input_rows=len(original), assigned_inputs=len(mapped_ids), genes=len(genes),
                files={f:sha(output / (f + ".tsv")) for f in [*checks,"genes"]}, **sizes)


def main():
    global args
    if not __debug__:
        raise SystemExit("Enable assertions by running Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java","jar","rscript","work","receipt","source"):
        parser.add_argument("--" + flag,type=lambda v: Path(v).resolve(),required=flag != "source")
    parser.add_argument("--fetch",action="store_true",help="Also check the Java download operation")
    args = parser.parse_args()
    args.work.mkdir(parents=True)
    assert not args.receipt.exists()
    data = stage()
    synthetic(data)
    cases = ("release","boundary")
    subprocess.run([args.rscript, "--vanilla", R, *cases], cwd=args.work, timeout=300, check=True)
    results = {}
    for name in cases:
        path = args.work / name
        folder = path / "data"
        result = run(name + "-cli","compare","--input",folder / TABLE,"--regions",folder)
        results[name] = check(path,result)
    assert results["release"]["input_rows"] == 8854
    assert results["release"]["assigned_inputs"] == 8772
    run("missing","compare","--input",args.work / "missing.txt","--regions",data,expected=3)
    invalid = args.work / "invalid.txt"
    invalid.write_text("Study\tTrait_reported\nonly\tinvalid\n")
    run("invalid","compare","--input",invalid,"--regions",data,expected=2)
    if args.fetch:
        fetched = run("download","fetch")
        for name, digest in SHA.items():
            if name.endswith(".txt"):
                assert sha(fetched / "data" / name) == digest, name
        assert check(args.work / "release",fetched) == results["release"]
    receipt = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)), reference_sha256=sha(R),
                   tool="otargen compare", source_commit=COMMIT, upstream_sha256=SHA,
                   versions=(args.work / "versions.txt").read_text().splitlines(),
                   checked_fetch=args.fetch, comparisons=results, exits=[0,2,3])
    with args.receipt.open("x", encoding="utf8") as stream:
        print(json.dumps(receipt,indent=2),file=stream)
    for case,r in results.items():
        print(case, {k:v for k,v in r.items() if k != "files"})


if __name__ == "__main__":
    main()
