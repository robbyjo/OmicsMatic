"""Compare the packaged plant alignment profiles with separate original MUMmer builds on synthetic FASTA."""

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

BETA = "4.0.0beta2"
STABLE = "4.0.0"
PROFILES = {
    "p102-anchor": (BETA, "", ""),
    "p102-centromere": (BETA, "", ""),
    "p102-collinearity": (BETA, "-c 100 -L 1000", ""),
    "p102-paper": (BETA, "--mum --noextend -L 1000", "-1 -l 50 -i 95"),
    "p102-script": (BETA, "--mum --noextend -L 1000", "-1 -i 95"),
    "p248": (STABLE, "--mum -c 100 -l 50 -g 500", "-1"),
}
TOOLS = ("nucmer", "delta-filter", "show-coords")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def fixtures(d, mode):
    import random

    r = random.Random(102248)

    def artificial(n):
        return "".join(r.choice("ACTG") for _ in range(n))

    a, b = artificial(6200), artificial(5700)
    q1 = a[:1900] + artificial(9) + a[1900:4300] + a[4310:]
    q2 = b.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    if mode == "empty":
        q1 = artificial(2550)
        q2 = artificial(2340)
    if mode == "short":
        q1 = a[10:275]
        q2 = b[57:285]
    for name, s, t in [("reference", a, b), ("query", q1, q2)]:
        (d / (name + ".fa")).write_text(">chr01 first\n" + s + "\n>chr02\n" + t + "\n")


def delta(path):
    header, body = path.read_bytes().split(b"\n", 1)
    ref, qry = [Path(v.decode()) for v in header.split()]
    assert ref.is_absolute() and ref.parent == qry.parent
    assert ref.name == "reference.fa" and qry.name == "query.fa"
    assert body.startswith(b"NUCMER\n")
    return body


def compare(a, d, profile, kind, version, runtime, direct):
    _, flags, filter_flags = PROFILES[profile]
    fixtures(d, kind)
    plain = ["reference.fa", "query.fa"]
    inputs = []
    for f in plain:
        path = d / (f + ".gz")
        path.write_bytes(gzip.compress((d / f).read_bytes().replace(b"\n", b"\r\n")))
        inputs.append(path)
    before = [sha(p) for p in inputs]

    def upstream(command, args, result=None):
        r = subprocess.run([direct / command, *args], cwd=d, capture_output=True, timeout=60)
        assert r.returncode == 0, (command, r.stderr[-400:])
        if result:
            (d / result).write_bytes(r.stdout)

    upstream("nucmer", [*flags.split(), "-t", "1", "-p", "alignments", *plain])
    chosen = "alignments.delta"
    if filter_flags:
        upstream("delta-filter", [*filter_flags.split(), chosen], "selected.delta")
        chosen = "selected.delta"
    upstream("show-coords", ["-THrd", chosen], "alignments.coords")
    if profile == "p248":
        upstream("show-coords", ["-T", "-H", chosen], "guide.coords")

    def invoke(dest, code=0, programs=runtime):
        cmd = [
            a.java,
            "-jar",
            a.jar,
            "mummer",
            "align",
            "--profile",
            profile,
            "--reference",
            inputs[0],
            "--query",
            inputs[1],
            "--runtime",
            programs,
            "--out",
            dest,
            "--no-config",
        ]
        z = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=90)
        assert z.returncode == code, (profile, kind, z.returncode, z.stderr[-650:])
        if code:
            assert ("FAIL2" if code == 2 else "SKIP3") in z.stderr
            if dest != "result":
                assert not any(
                    (d / dest / f).exists()
                    for f in ("alignments.delta", "selected.delta", "alignments.coords", "run")
                )
                assert json.loads((d / dest / "analysis-status.json").read_text())["exit_code"] == code

    invoke("result")
    out = d / "result"
    assert [sha(p) for p in inputs] == before
    assert not (out / "run").exists()
    assert (out / "selected.delta").exists() == bool(filter_flags)
    assert (out / "guide.coords").exists() == (profile == "p248")
    hashes = {}
    for filename in ("alignments.delta", "selected.delta", "alignments.coords", "guide.coords"):
        path = d / filename
        if not path.exists():
            continue
        orig = delta(path) if filename.endswith(".delta") else path.read_bytes()
        other = delta(out / filename) if filename.endswith(".delta") else (out / filename).read_bytes()
        assert orig == other, (profile, kind, filename)
        hashes[filename] = digest(orig)
    with (out / "summary.tsv").open() as f:
        (stats,) = csv.DictReader(f, delimiter="\t")
    assert (
        stats["profile"] == profile
        and stats["version"] == version
        and stats["coordinate_input"] == chosen
    )
    lines = (out / "alignments.coords").read_text().splitlines()
    count = len(lines)
    assert int(stats["selected_alignments"]) == count
    assert all(len(l.split("\t")) == 11 for l in lines)
    if profile == "p248":
        guide = (out / "guide.coords").read_text().splitlines()
        assert sorted(["\t".join(l.split("\t")[:7] + l.split("\t")[9:]) for l in lines]) == sorted(guide)
    if kind == "events":
        assert count > 0 and any(l.split("\t")[8] == "-1" for l in lines)
        if profile == "p248":
            gaps = delta(out / "alignments.delta").splitlines()
            assert any(l.startswith(b"-") for l in gaps) and any(l.isdigit() and int(l) > 0 for l in gaps)
    elif kind == "empty" or profile == "p102-collinearity":
        assert count == 0
    else:
        assert count == 2
    status = json.loads((out / "analysis-status.json").read_text())["status"]
    assert status == ("completed" if count else "NO_RESULT")
    warnings = (out / "WARNINGS.md").read_text()
    if not count:
        assert "NO_RESULT" in warnings
    if profile in ("p102-paper", "p102-script"):
        assert "paper and script differ" in warnings
    snapshot = {p.name: sha(p) for p in out.iterdir()}
    invoke("result", 2)
    assert snapshot == {p.name: sha(p) for p in out.iterdir()}
    if kind == "events" and profile in ("p102-paper", "p248"):
        invoke("wrong", 2, a.beta if version == STABLE else a.stable)
        invoke("absent", 3, d / "missing")
        inputs[1].write_bytes(gzip.compress(b">Q\nACG\n>Q\nCTA\n"))
        invoke("duplicate", 2)
    return {"rows": count, "sha256": hashes, "status": status, "collision_preserved": True}


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    for opt in ("jar", "beta", "stable", "direct-beta", "direct-stable", "out"):
        p.add_argument("--" + opt, required=True, type=lambda s: Path(s).resolve())
    a = p.parse_args()
    if a.out.exists():
        p.error("Choose a new output file")
    paths = {BETA: (a.beta, a.direct_beta), STABLE: (a.stable, a.direct_stable)}
    result = {"jar_sha256": sha(a.jar), "executables": {}, "trials": {}}
    for v, (runtime, direct) in paths.items():
        for f in TOOLS:
            assert not (direct / f).samefile(runtime / f)
            result["executables"][v + "/" + f] = sha(runtime / f)
            result["executables"]["direct/" + v + "/" + f] = sha(direct / f)
    cases = [(name, "events") for name in PROFILES] + [(name, "empty") for name in ("p102-paper", "p248")]
    cases.extend((name, "short") for name in ("p102-anchor", "p102-collinearity", "p248"))
    for profile, kind in cases:
        with tempfile.TemporaryDirectory() as name:
            version = PROFILES[profile][0]
            result["trials"][profile + "-" + kind] = compare(
                a, Path(name), profile, kind, version, *paths[version]
            )
    result["controls"] = {"duplicate_ids": "FAIL2", "wrong_release": "FAIL2", "missing": "SKIP3"}
    with a.out.open("x") as target:
        json.dump(result, target, indent=2)


if __name__ == "__main__":
    main()
