# SPDX-License-Identifier: GPL-3.0-or-later
"""R047. Compare complete Java site VCFs with svimmer v0.1 on Linux and 64-bit CPython 3.12."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

import pysam
import pysam.libctabix


ENGINE = "69b6d1078be2acd4eee76c5a032f44a6085bf2c6"
INPUT_REVISION = "2af9ccf1ac056b9516c25ec4a0121657a9f9ab8e"
SOURCES = {
    "svimmer": "f708f326d4ed82463a78b983e599861edc3087332c3f674a1e7a4d2f84500b2d",
    "sv.py": "85ab205c6a83ba576a51740b820766abe84be2baf9ebf9df851210d673efffa0",
    "utilities.py": "8a86f473eddd971e7f66dfbcdea73787b97b33b13f991a516a27cc209dae70bb",
}
FIXTURES = {
    "test_vcfs": "d9cda0e180e35b301e95714d52c2a8872e591b7a054cb7f29e3d0bbb0346f7b5",
    "test/HG002_30x_Manta_v1.6.0_test_data.vcf.gz": "d6639c62b8ef6997c8afec2db744872920414b6d71c9d24b2299640e97b77370",
    "test/HG002_30x_Manta_v1.6.0_test_data.vcf.gz.tbi": "f083632ee56751618124665b19a6519858589740059fcf8f88abbab7f1a4ad42",
    "test/HG003_30x_Manta_v1.6.0_test_data.vcf.gz": "11a725028ff710b970e60f1dc9461f5941a5fbe31dad97282a32e5db8c5581e0",
    "test/HG003_30x_Manta_v1.6.0_test_data.vcf.gz.tbi": "2e39364c91f443859f752f60fa411a2a19dbfa6a35b0a466550aa91a140a7cb5",
    "test/HG004_30x_Manta_v1.6.0_test_data.vcf.gz": "67d28eba0f6d49147d1ec13b2f67c7f112b83765bc5aeeaceda397bdced22ee9",
    "test/HG004_30x_Manta_v1.6.0_test_data.vcf.gz.tbi": "86e1090184ea26a3ae377bc5e3749123928882d911ed2edff08c517f0dc24136",
}
SEED = 471206
CHROMS = ("chr20", "chrX")
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=64444167>
##contig=<ID=chrX,length=156040895>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">
##INFO=<ID=SVSIZE,Number=1,Type=Integer,Description="Size">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
"""


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pinned(folder, expected):
    for name, digest in expected.items():
        if sha(folder / name) != digest:
            raise ValueError(f"Wrong input digest for {name}")


def copy_pinned(source, dest, pins):
    pinned(source, pins)
    for name in pins:
        target = dest / name
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(source / name, target)
    pinned(dest, pins)


def controls(folder):
    """Construct three sorted call sets per exercise, retaining equal-position order."""
    rng = random.Random(SEED)
    files = [[], [], []]

    def add(i, chrom, pos, kind, suffix=""):
        name = f"v{i}_{len(files[i])}"
        info = f"SVTYPE={kind}" + suffix
        files[i].append((chrom, pos, f"{chrom}\t{pos}\t{name}\tN\t<{kind}>\t.\tPASS\t{info}\n"))

    if folder.name == "ties":
        # Distinct tied coordinates on either side of CPython set growth thresholds.
        for base, n in [(10000, 6), (20000, 21), (30000, 80)]:
            for k in range(n):
                add(k % 3, "chr20", base + 2 * k, "DEL", ";SVLEN=-120")
        for i in range(3):
            add(i, "chrX", 9000, "INS")
    elif folder.name == "aliases":
        for i, kind in enumerate(("DEL", "DEL_ALU", "DEL_LINE1")):
            add(i, "chr20", 1000 + i, kind, (";END=1100;SVSIZE=900", ";SVSIZE=-100;SVLEN=700", ";SVLEN=-100")[i])
            add(i, "chr20", 3000, ("BND", "TRA", "UNK")[i])
            add(i, "chrX", 200, ("INS", "DEL", "INV")[i])
            add(i, "chrX", 5000, "DEL", ";NUM_MERGED_SVS=8;STDDEV_POS=2,3;END=5210")
        for k, kind in enumerate(("ALU", "LINE1", "SVA", "DUP", "CNV", "INVDUP", "INV", "INS")):
            add(k % 3, "chr20", 9000 + k, kind, f";END={9100 + k * 500}")
    elif folder.name == "limits":
        for i in range(3):
            # Independently cross the start, size and end boundaries.
            add(i, "chr20", (1000, 1010, 1021)[i], "DEL", ";SVLEN=-50")
            add(i, "chr20", 3000, "DEL", f";SVLEN=-{(50, 54, 59)[i]}")
            add(i, "chrX", (1000, 1010, 1010)[i], "DEL", f";END={(1050, 1061, 1065)[i]}")
            add(i, "chrX", 4000, "INS")
    elif folder.name == "joins":
        for chrom in CHROMS:
            add(0, chrom, 1000, "DEL", ";SVLEN=-80")
            add(0, chrom, 1300, "DEL", ";SVLEN=-80")
            add(1, chrom, 1150, "DEL", ";SVLEN=-80")  # Joins both anchors.
            add(1, chrom, 8000, "INS")  # Unmatched queries produce no site.
            add(2, chrom, 1350, "DEL", ";SVLEN=-80")  # Joins through the previous member.
            add(2, chrom, 1000, "INS")
    else:
        assert folder.name == "seeded"
        for i in range(3):
            for chrom in CHROMS:
                for _ in range(250):
                    pos = rng.randint(500, 30000)
                    kind = rng.choice(("INS", "DEL", "DEL", "DUP", "INV", "BND", "TRA"))
                    add(i, chrom, pos, kind, f";END={pos + rng.randint(40, 600)}")
    folder.mkdir()
    paths = []
    for i, rows in enumerate(files):
        path = folder / f"calls-{i}.vcf.gz"
        lines = [r[2] for r in sorted(rows, key=lambda r: r[:2])]
        with pysam.BGZFile(str(path), "wb") as stream:
            stream.write((HEADER + "".join(lines)).encode())
        pysam.tabix_index(str(path), preset="vcf")
        paths.append(path)
    return paths


def inspect_inputs(files, chroms):
    """Check every indexed query against a separate sequential gzip scan."""
    result = {}
    for path in files:
        with gzip.open(path, "rt", encoding="utf8") as stream:
            lines = [line.rstrip("\r\n") for line in stream if not line.startswith("#")]
        counts = {}
        with pysam.TabixFile(str(path)) as index:
            for chrom in chroms:
                expected = [s for s in lines if s.startswith(chrom + "\t")]
                assert expected and list(index.fetch(chrom)) == expected, (path.name, chrom)
                counts[chrom] = len(expected)
        result[path.name] = dict(vcf_sha256=sha(path), tbi_sha256=sha(Path(str(path) + ".tbi")), counts=counts)
    return result


def run(command, cwd):
    r = subprocess.run(command, capture_output=True, cwd=cwd, timeout=120)
    if r.returncode:
        raise RuntimeError(f"{cwd.name} exited {r.returncode}: {r.stderr[-500:].decode(errors='replace')}")
    return r


def check(folder, engine, java, jar, files, chroms, **options):
    folder.mkdir()
    manifest = folder / "inputs.txt"
    manifest.write_bytes("".join(f"{p.resolve()}\n" for p in files).encode())
    manifest_sha = sha(manifest)
    inputs = inspect_inputs(files, chroms)
    count = sum(sum(v["counts"].values()) for v in inputs.values())
    orig = folder / "original.vcf"
    dest = folder / "result"
    upstream = [sys.executable, "-E", "-s", "-B", "-u", engine / "svimmer", manifest, *chroms,
                "--threads", "1", "--output", orig]
    native = [java, "-jar", jar, "svimmer", "--input", manifest, "--chromosomes", ",".join(chroms),
              "--out", dest, "--no-config", "--no-log"]
    for name, value in options.items():
        flag = "--" + name.replace("_", "-")
        native.extend([flag, str(value).lower()])
        if value is True:
            upstream.append(flag)
        else:
            upstream.extend(["--" + name, str(value)])

    # v0.1 can swallow ValueError and merely print a missing-contig warning.
    result = run(upstream, folder)
    if result.stdout.strip() or result.stderr.strip():
        raise RuntimeError(f"{folder.name}: unexpected upstream diagnostics: "
                           + (result.stdout + result.stderr)[-500:].decode(errors="replace"))
    j = run(native, folder)
    assert sha(manifest) == manifest_sha and inspect_inputs(files, chroms) == inputs
    status = json.loads((dest / "analysis-status.json").read_bytes())
    assert status == {"status": "completed", "exit_code": 0}, (folder.name, status)
    assert (dest / "manifest.yaml").read_text(encoding="utf8").strip()
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf8").strip()
    assert warnings and all(s not in warnings for s in ("FAIL2", "SKIP3", "NO_RESULT"))
    assert "absent from VCF" not in warnings and "STDDEV_POS" in warnings
    actual = dest / "merged.vcf"
    expected = orig.read_bytes()
    observed = actual.read_bytes()
    if expected != observed:
        mismatch = next((i for i, (a, b) in enumerate(zip(expected, observed)) if a != b),
                        min(len(expected), len(observed)))
        raise AssertionError((folder.name, "first differing byte", mismatch, "line", expected[:mismatch].count(b"\n") + 1))
    rows = [line.split("\t") for line in expected.decode().splitlines() if not line.startswith("#")]
    assert rows and all(len(row) == 8 for row in rows)
    assert list(dict.fromkeys(row[0] for row in rows)) == list(chroms)
    with (dest / "summary.tsv").open(encoding="utf8") as stream:
        summary = list(csv.reader(stream, delimiter="\t"))
    assert [row[0] for row in summary] == ["metric", "input_files", "chromosomes", "input_records", "sites", "tied_sites"]
    assert summary[0] == ["metric", "value"]
    metrics = {key: int(value) for key, value in summary[1:]}
    assert [metrics[k] for k in ("input_files", "chromosomes", "input_records", "sites")] == [
        len(files), len(chroms), count, len(rows)]
    assert 0 <= metrics["tied_sites"] <= len(rows)
    joined = options.get("join_mode")
    tag = "NUM_JOINED_SVS=" if joined else "NUM_MERGED_SVS="
    represented = [int(row[7].rsplit(tag, 1)[1].split(";")[0]) for row in rows]
    if joined:
        assert len(rows) == sum(inputs[files[0].name]["counts"].values())
    else:
        assert sum(represented) == count
    if options.get("ids"):
        assert all(len(row[7].rsplit("MERGED_IDS=", 1)[1].split(";")[0].split(",")) == n
                   for row, n in zip(rows, represented))
    if metrics["tied_sites"]:
        assert "tied" in warnings
    if folder.name == "aliases":
        assert sorted(represented) == [1, 1, 2, 2, 3, 3, 8] and "alias" in warnings.lower()
    if folder.name == "ignore":
        assert sorted(represented) == [3, 3, 3, 3, 8]
    if folder.name in {"limits", "no_size_limit", "exact"}:
        assert len(rows) == {"limits": 7, "no_size_limit": 6, "exact": 10}[folder.name]
    if folder.name == "ties":
        assert represented == [6, 21, 80, 3] and metrics["tied_sites"] == 3
    if folder.name == "join":
        assert represented == [3, 3, 3, 3]
    return dict(options=options, chromosomes=chroms, inputs=inputs, counts=metrics, bytes=len(expected),
                upstream_sha256=sha(orig), java_sha256=sha(actual), byte_match=True,
                warnings=warnings.replace(str(folder.parent), "<tmp>"), upstream_warnings=[],
                java_stderr=j.stderr.decode(errors="replace").strip().replace(str(folder.parent), "<tmp>"))


def main():
    if not __debug__ or sys.implementation.name != "cpython" or sys.version_info[:2] != (3, 12) \
            or sys.hash_info.width != 64 or sys.maxsize != 2**63 - 1 or sys.platform != "linux":
        raise SystemExit("Use 64-bit CPython 3.12 on Linux with assertions enabled for v0.1 tie ordering.")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "upstream", "fixtures", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    if java is None:
        raise SystemExit("Supply the Java executable.")
    java = Path(java).resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    binaries = dict(jar=jar, java=java, python=Path(sys.executable), pysam_tabix=Path(pysam.libctabix.__file__),
                    verifier=Path(__file__))
    hashes = {k + "_sha256": sha(p) for k, p in binaries.items()}
    cases = {}
    with tempfile.TemporaryDirectory(prefix="svimmer-v01-") as tmp:
        root = Path(tmp).resolve()
        engine = root / "v01"
        fixture = root / "fixture"
        copy_pinned(args.upstream, engine, SOURCES)
        copy_pinned(args.fixtures, fixture, FIXTURES)
        trio = [fixture / s for s in (fixture / "test_vcfs").read_text(encoding="utf8").splitlines()]
        assert trio == [fixture / k for k in FIXTURES if k.endswith(".vcf.gz")]
        prepared = root / "controls"
        prepared.mkdir()
        generated = {name: controls(prepared / name) for name in ("ties", "aliases", "limits", "joins", "seeded")}

        def compare(label, source, **kwargs):
            files, chroms = (trio, ("chr20",)) if source == "trio" else (generated[source], CHROMS)
            cases[label] = check(root / label, engine, java, jar, files, chroms, **kwargs)

        compare("trio", "trio")
        compare("trio_ids", "trio", ids=True)
        compare("ties", "ties", ids=True)
        compare("aliases", "aliases", ids=True)
        compare("ignore", "aliases", ids=True, ignore_types=True)
        compare("limits", "limits", ids=True, max_distance=10, max_size_difference=4)
        compare("no_size_limit", "limits", ids=True, max_distance=10, max_size_difference=-1)
        compare("exact", "limits", max_distance=0, max_size_difference=0)
        compare("join", "joins", join_mode=True, ids=True)
        compare("join_ignore", "joins", join_mode=True, ignore_types=True)
        compare("seeded", "seeded", ids=True)
        compare("seeded_wide", "seeded", ids=True, max_distance=12000, max_size_difference=-1)
        pinned(engine, SOURCES)
        pinned(fixture, FIXTURES)
    pinned(args.upstream, SOURCES)
    pinned(args.fixtures, FIXTURES)
    assert hashes == {k + "_sha256": sha(p) for k, p in binaries.items()}
    report = dict(status="verified", release="v0.1", engine_commit=ENGINE, fixture_commit=INPUT_REVISION,
                  source_sha256=SOURCES, fixture_sha256=FIXTURES, seed=SEED, python=sys.version.split()[0],
                  pysam=pysam.__version__, case_count=len(cases), cases=cases, **hashes)
    with args.out.open("x", encoding="utf8") as output:
        json.dump(report, output, indent=2, sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    main()
