"""Check the original IntOGen example prostate mutation cohort using the matched dNdScv hg19 reference."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run(args):
    src, work = args.source.resolve(), args.out.resolve()
    work.mkdir(parents=True, exist_ok=False)
    inputs = src / "test/pipeline/input/cbioportal_prad_broad"
    assert digest(inputs / "data_mutations_extended.txt") == "32a58f22150a00656bc177602ba31613a65da3c862148e137388ab55b41fef93"
    assert digest(inputs / "metadata.yaml") == "147fde690ad48808a1d9fbf3d1a931f89faeada53441bb06f4bb7491f9672169"
    original = src / "build/containers/dndscv/dndscv.R"
    assert digest(original) == "7cdfd0c8e9339fd0ab03eb7317e3b0f765f5703a56dd5a858aaa83540089fd03"
    ref = args.datasets.resolve() / "dndscv/RefCDS.rda"
    assert digest(ref) == "d742fbb847e2317eb0f5a17977633c3b9c5da0425777d75092ad48b6f2eb4116"
    subprocess.run([str(args.openvar.absolute()), "groupby", str(inputs), "--header", "-g", "DATASET",
                    "-q", "-s", "gzip > ${GROUP_KEY}.parsed.tsv.gz"], check=True, cwd=work)
    source = work / "CBIOP_WXS_PRAD_BROAD.parsed.tsv.gz"
    sys.path.insert(0, str(src / "core"))
    from intogen_core.formatters import dndscv
    with gzip.open(work / "input.tsv.gz", "wt") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(dndscv.HEADER)
        w.writerows(dndscv.parse(str(source)))
    with gzip.open(work / "empty.tsv.gz", "wt") as out:
        out.write("\t".join(dndscv.HEADER) + "\n")
    env = dict(os.environ, INTOGEN_DATASETS=str(ref.parent.parent), R_LIBS_USER=str(args.r_library.resolve()),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for case in ("input", "empty"):
        dest = work / case
        dest.mkdir()
        with (dest / "run.log").open("w") as log:
            command = ["Rscript", "--vanilla", str(original), str(work / (case + ".tsv.gz"))]
            command.extend(str(dest / (k + ".tsv.gz")) for k in ("dnds", "annotmuts", "genemuts"))
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)


def compare(args):
    input_root = args.direct
    with gzip.open(input_root / "CBIOP_WXS_PRAD_BROAD.parsed.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 5764 or len({r["SAMPLE"] for r in rows}) != 112 or any(
            (r["GENOMEREF"], r["PLATFORM"], r["CANCER"]) != ("hg19", "WXS", "PRAD") for r in rows):
        raise ValueError("Source-example cohort differs")
    expected = {"dnds": ("cohort.dndscv.tsv.gz", 20091), "annotmuts": ("cohort.dndscv_annotmuts.tsv.gz", 5746),
                "genemuts": ("cohort.dndscv_genemuts.tsv.gz", 20091)}
    tables = {}
    for name, (output, n) in expected.items():
        with gzip.open(input_root / "input" / (name + ".tsv.gz"), "rb") as a, gzip.open(args.package / output, "rb") as b:
            original, packaged = a.read(), b.read()
        if original != packaged or original.count(b"\n") != n + 1:
            raise ValueError("Gene, sample, order or value differs: " + name)
        with gzip.open(input_root / "empty" / (name + ".tsv.gz"), "rb") as a:
            if len(a.read().splitlines()) != 1:
                raise ValueError("Expected upstream fitting error producing header only")
        tables[name] = dict(rows=n, fields=len(original.split(b"\n",1)[0].split(b"\t")), decompressed_bytes_equal=True)
    direct_log = (input_root / "input/run.log").read_text()
    if "Same mutations observed in different sampleIDs" not in direct_log:
        raise ValueError("Expected upstream study caution missing")
    if "dndsCV raised an error" not in (input_root / "empty/run.log").read_text():
        raise ValueError("Expected original error message missing")
    missing = args.empty_process.read_text()
    if args.empty_exit == 0 or not any(x in missing.lower() for x in ("header", "fit", "empty", "mutation", "input", "dndscv")):
        raise ValueError("Packaged zero-information run lacked a visible nonzero diagnosis")
    report = dict(status="PASS", source_commit="ac28bb1326985aa49103914ef3c6b8474e063d89",
                  jar_sha256=digest(args.jar), cohort="CBIOP_WXS_PRAD_BROAD", assembly="hg19",
                  samples=112, donors=112, input_mutations=len(rows), tables=tables,
                  upstream_warning="Same mutations observed in different sampleIDs. Verify independence before interpreting recurrence.",
                  empty_control=dict(original_exit=0, original_header_only_outputs=3,
                                     packaged_exit=args.empty_exit, packaged_diagnosis=True),
                  scope="Example-profile method control. The released input is in hg19 and uses dNdScv's matching package reference without the full pipeline's default hg38 liftover.")
    with args.receipt.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    direct = sub.add_parser("direct")
    for key in ("source", "datasets", "openvar", "r-library", "out"):
        direct.add_argument("--" + key, required=True, type=Path)
    c = sub.add_parser("compare")
    for key in ("direct", "package", "empty-process", "jar", "receipt"):
        c.add_argument("--" + key, required=True, type=Path)
    c.add_argument("--empty-exit", type=int, required=True)
    args = parser.parse_args()
    run(args) if args.mode == "direct" else compare(args)
