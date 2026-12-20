#!/usr/bin/env python3
"""Run the original version-pinned statistical profiler and compare the Java adapter on Linux."""
import argparse
import hashlib
import json
import subprocess
import tempfile
import struct
from pathlib import Path


def numbers(*v):
    return struct.pack("<" + len(v) * "Q", *v)


def label(name):
    b = name.encode()
    return numbers(len(b)) + b


def fixtures(folder):
    # The historical bincode layout is specific to the x86-64 0.6.1 binary.
    # Integer keys and counts only. No reads or biological identifiers.
    def group(start, name, length):
        return (numbers(400, *range(start, start + 400)) + b"\x01" + numbers(0)
                + label(name) + label("marker") + numbers(200, 31, length, 30))

    def sample(file, name, a, b):
        pairs = [(i + start, count) for start, count in [(100, a), (550, b), (1300, 3)]
                 if count for i in range(400)]
        blob = numbers(len(pairs)) + b"".join(struct.pack("<QI", *p) for p in pairs)
        blob += numbers(200, 31) + label(name) + b"\0\0" + struct.pack("<d", 150.)
        (folder / file).write_bytes(blob)

    (folder / "catalog.syldb").write_bytes(numbers(2) + group(100, "first.fa", 80000)
                                           + group(550, "second.fa", 160000))
    sample("one.sylsp", "sample A", 60, 40)
    sample("two.sylsp", "sample B", 0, 50)
    sample("empty.sylsp", "absent", 0, 0)
    (folder / "samples.tsv").write_text("sample_file\tsketch\nsample A\tone.sylsp\n"
                                         "sample B\ttwo.sylsp\nabsent\tempty.sylsp\n", encoding="utf8")


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "sylph", "out"):
        parser.add_argument("--" + arg, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new JSON receipt file")
    pins = json.loads(Path(__file__).with_name("sources.json").read_bytes())["runtime"]
    if sha(args.sylph) != pins["binary_sha256"]:
        parser.error("Use the pinned Bioconda binary")
    result = dict(jar_sha256=sha(args.jar), executable_sha256=sha(args.sylph),
                  verifier_sha256=sha(Path(__file__)), checks={})
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp) / "profile check"
        root.mkdir()
        fixtures(root)

        def native(*names):
            return subprocess.run([args.sylph, "profile", "-t", "1", "catalog.syldb", *names],
                                  cwd=root, capture_output=True, check=True, timeout=45).stdout

        def test(tag, code, status, samples="samples.tsv", exe=args.sylph):
            out = root / tag
            cmd = [args.java, "-XX:ActiveProcessorCount=1", "-Xmx384m", "-jar", args.jar,
                   "sylph", "profile", "--sylph", exe, "--samples", samples,
                   "--database", "catalog.syldb", "--out", out, "--timeout", "30"]
            p = subprocess.run(cmd, cwd=root, timeout=55, capture_output=True)
            assert p.returncode == code, (tag, p.returncode, p.stderr[-800:])
            assert json.loads((out / "analysis-status.json").read_bytes()) == dict(status=status, exit_code=code)
            if code:
                assert {f.name for f in out.iterdir()} == {"analysis-status.json", "WARNINGS.md", "manifest.yaml"}
                token = "SKIP3" if code == 3 else "FAIL2"
                assert token in (out / "WARNINGS.md").read_text() and token in p.stderr.decode()
            result["checks"][tag] = dict(status=status, exit_code=code)
            return out

        baseline = native("one.sylsp", "two.sylsp", "empty.sylsp")
        full = test("mixed", 0, "completed")
        assert (full / "profile.tsv").read_bytes() == baseline
        assert (full / "abundance.tsv").read_text().splitlines() == [
            "sample_file\tgenome_file\ttaxonomic_abundance\tsequence_abundance",
            "sample A\tfirst.fa\t60.0000\t42.8571",
            "sample A\tsecond.fa\t40.0000\t57.1429",
            "sample B\tsecond.fa\t100.0000\t100.0000"]
        assert (full / "samples.tsv").read_text().splitlines() == [
            "sample_file\tgenomes\tstatus", "sample A\t2\tcompleted", "sample B\t1\tcompleted",
            "absent\t0\tNO_RESULT"]
        assert "no reported genomes" in (full / "WARNINGS.md").read_text()
        result["output_sha256"] = {k: sha(full / k) for k in ["profile.tsv", "samples.tsv", "abundance.tsv"]}
        header = "sample_file\tsketch\n"
        (root / "zero.tsv").write_text(header + "absent\tempty.sylsp\n")
        empty = test("zero", 0, "NO_RESULT", "zero.tsv")
        assert (empty / "profile.tsv").read_bytes() == native("empty.sylsp") == b""
        assert len((empty / "abundance.tsv").read_text().splitlines()) == 1
        assert "NO_RESULT" in (empty / "WARNINGS.md").read_text()
        (root / "bad.tsv").write_text(header + "wrong name\tone.sylsp\n")
        test("wrong-label", 2, "failed", "bad.tsv")
        test("missing", 3, "skipped", exe=root / "missing-sylph")
        (root / "one.sylsp").write_bytes(b"short")
        test("truncated", 2, "failed")
        fixtures(root)
        (root / "catalog.syldb").write_bytes(numbers(0))
        test("bad-database", 2, "failed")
    result["status"] = "verified"
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
