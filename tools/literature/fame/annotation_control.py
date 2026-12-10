"""Compare FAME annotation preparation against the author-supplied matrices."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess

COMMIT = "cfdd03f241400ff9dc045370540204013d65fb99"
SOURCES = {
    "small.bim": "5b32ecb5db1691339ca06677364a80f425967f7b491fd145fbf58bc8b067a36a",
    "single-bin/single.annot.small.txt": "dbb69026acb9634442dd41c4db43e0a09c0102915d69f832384ee08e880e12f0",
    "multi-bin/multi-annot.txt": "bf64286e8a4c827e61a45bfabd7b3b2d68a71946dfe8c2656c3cc947fb32e53a",
}


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(jar, example, out):
    for name, expected in SOURCES.items():
        if digest(example / name) != expected:
            raise ValueError("Original example digest differs for " + name)
    out.mkdir()
    bim = example / "small.bim"
    ids = [line.split()[1] for line in bim.read_text().splitlines()]
    assert len(ids) == len(set(ids)) == 100
    cases = {}
    for label, name in (("single", "single-bin/single.annot.small.txt"), ("multi", "multi-bin/multi-annot.txt")):
        source = example / name
        observed = [line.split() for line in source.read_text().splitlines()]
        assert len(observed) == len(ids)
        bins = []
        for row in observed:
            assert row.count("1") == 1 and set(row) <= {"0", "1"}
            bins.append(row.index("1"))
        assignment = out / (label + "-assignments.tsv")
        assignment.write_text("variant\tbin\n" + "".join(f"{id_}\t{bin_}\n" for id_, bin_ in reversed(list(zip(ids, bins)))))
        modes = [("keyed", ["--assignments", str(assignment)])]
        if label == "single":
            modes.append(("default", []))
        for mode, flags in modes:
            key = label + "-" + mode
            dest = out / key
            subprocess.run(["java", "-jar", str(jar), "fame", "annotations", "--bim", str(bim),
                            *flags, "--out", str(dest)], check=True)
            result = dest / "annotations.txt"
            assert result.read_bytes() == source.read_bytes()
            with (dest / "bins.tsv").open() as stream:
                counts = {int(r["bin"]): int(r["variants"]) for r in csv.DictReader(stream, delimiter="\t")}
            assert counts == dict(Counter(bins))
            cases[key] = {"rows": len(ids), "bin_counts": counts, "source": name,
                          "annotations_sha256": digest(result), "byte_identical": True}
    report = {"status": "PASS", "jar_sha256": digest(jar), "upstream_commit": COMMIT, "input_sha256": SOURCES,
              "cases": cases, "validator_sha256": digest(Path(__file__))}
    (out / "qualification.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "example", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    check(args.jar.resolve(), args.example.resolve(), args.out.resolve())
