"""Run the original UW IBDseq binary and the bundled caller against the same measured CEU panel."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

SOURCE = "https://faculty.washington.edu/browning/ibdseq/ibdseq.r1206.jar"
REFERENCE = "gs://fhs-data/joehanes/omicsmatic/references/ibd/47c93e09309fe0c6/ceu.vcf.gz#1796343290039445"
VCF_SHA = "47c93e09309fe0c6c77ad4de9ebb1bd2584a7f510d3ff80f8a5618befeac0374"
ENGINE_SHA = "6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1"
OPTIONS = {
    "threads": "nthreads", "ibd-lod": "ibdlod", "ibd-trim": "ibdtrim", "min-alleles": "minalleles",
    "r2-window": "r2window", "r2-max": "r2max", "error-max": "errormax", "error-prop": "errorprop",
    "exclude-samples": "excludesamples", "exclude-markers": "excludemarkers", "chrom": "chrom", "debug": "debug",
}
PROFILES = {
    "default": {},
    "exclude-strict": {"chrom": "22:20000000-21000000", "threads": "2", "ibd-lod": "2.5",
                       "ibd-trim": "0.25", "exclude-samples": "samples.txt", "exclude-markers": "markers.txt",
                       "error-max": "0.002", "error-prop": "0.1", "r2-window": "125", "r2-max": "0.1",
                       "min-alleles": "4", "debug": "true"},
    "unpruned": {"chrom": "22:23000000-", "threads": "2", "r2-window": "0", "r2-max": "1", "min-alleles": "3"},
    "null": {"chrom": "22:-21000000", "ibd-lod": "1000000"},
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def exclusions(root):
    with gzip.open(root / "ceu.vcf.gz", "rt") as f:
        samples = next(l.split()[9:] for l in f if l.startswith("#CHROM"))
        first = next(f).split()
        second = next(f).split()
        assert len(samples) == 99
    entries = {"samples.txt": samples[:2], "markers.txt": [first[2], second[0] + ":" + second[1]]}
    for name, ids in entries.items():
        data = ("\n".join(ids) + "\n").encode()
        path = root / name
        if path.exists():
            assert path.read_bytes() == data
        else:
            path.write_bytes(data)


def execute(root, profile, jar):
    options = dict(PROFILES[profile])
    for k in ("exclude-samples", "exclude-markers"):
        if k in options:
            options[k] = str(root / options[k])
    direct = jar is None
    label = "direct" if direct else "package"
    dest = root / label / profile
    dest.parent.mkdir(exist_ok=True)
    assert not dest.exists()
    if direct:
        dest.mkdir()
        cmd = ["java", "-jar", str(root / "ibdseq.r1206.jar"), "gt=" + str(root / "ceu.vcf.gz"),
               "out=" + str(dest / "segments")]
        cmd.extend(OPTIONS[k] + "=" + v for k, v in options.items())
    else:
        cmd = ["java", "-jar", str(jar), "ibdseq", "detect", "--vcf", str(root / "ceu.vcf.gz"), "--out", str(dest)]
        for k, v in options.items():
            cmd.extend(["--" + k, v])
    with (dest.parent / (profile + ".console")).open("x") as console:
        subprocess.run(cmd, cwd=root, stdout=console, stderr=subprocess.STDOUT, check=True)
    assert "End Time " in (dest / "segments.log").read_text()
    print(label, profile, "complete", flush=True)


def summary(directory):
    log = (directory / "segments.log").read_text()
    match = re.search(r"Data Statistics(.*?)Wallclock Time", log, flags=re.S)
    assert match
    products = {}
    for suffix in ["ibd", "hbd", "r2.filtered"]:
        path = directory / ("segments." + suffix)
        rows = path.read_bytes().splitlines()
        assert all(len(r.split(b"\t")) == (5 if suffix == "r2.filtered" else 8) for r in rows)
        products[suffix] = dict(rows=len(rows), sha256=sha(path), sorted_rows_sha256=hashlib.sha256(
            b"".join(r + b"\n" for r in sorted(rows))).hexdigest())
    return match.group(1).strip(), products


def compare(root, jar):
    cases = {}
    for name, options in PROFILES.items():
        stat1, a = summary(root / "direct" / name)
        stat2, b = summary(root / "package" / name)
        assert stat1 == stat2
        for product in a:
            assert a[product]["rows"] == b[product]["rows"]
            assert a[product]["sorted_rows_sha256"] == b[product]["sorted_rows_sha256"]
        cases[name] = dict(options=options, upstream=a, bundled=b, data_and_ibd_statistics=stat1.splitlines())
    assert cases["default"]["upstream"]["r2.filtered"]["rows"] > 0
    assert cases["default"]["upstream"]["ibd"]["rows"] > 0
    assert cases["unpruned"]["upstream"]["r2.filtered"]["rows"] == 0
    assert cases["null"]["upstream"]["ibd"]["rows"] == cases["null"]["upstream"]["hbd"]["rows"] == 0
    rec = dict(status="PASS", real_samples=99, real_sites=110940, build="GRCh37",
               scope="Released unmodified 1000 Genomes CEU genotypes, chromosome 22:20-24 Mb",
               reference_generation=REFERENCE, genotype_sha256=VCF_SHA, publisher_jar_sha256=ENGINE_SHA,
               final_package_sha256=sha(jar), cases=cases)
    (root / "ORIGINAL-COMPARISON.json").write_text(json.dumps(rec, indent=2) + "\n")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("operation", choices=["direct", "package", "compare"])
    cli.add_argument("root", type=Path)
    cli.add_argument("--jar", type=Path)
    args = cli.parse_args()
    root = args.root.resolve(strict=True)
    assert sha(root / "ceu.vcf.gz") == VCF_SHA
    assert sha(root / "ibdseq.r1206.jar") == ENGINE_SHA
    if args.operation == "compare":
        compare(root, args.jar.resolve(strict=True))
    else:
        exclusions(root)
        for name in PROFILES:
            execute(root, name, None if args.operation == "direct" else args.jar.resolve(strict=True))


if __name__ == "__main__":
    main()
