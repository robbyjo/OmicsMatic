# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline checks of CCS audit and generation with supplied human HG002 controls.

Requires samtools on PATH. --original is a direct CCS 6.4.0 product of
--subreads (DeepConsensus n1000). --revio is a complete 128-record BAM
sample of the NIST Revio HiFi output. No source files are modified.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile


SUMMARY = ("movie model version records molecules bases hifi hifi_bases passes min_length "
           "max_length min_passes max_passes").split()
MANDATORY = "QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL".split()
HIFI = struct.unpack("<f", struct.pack("<f", 0.99))[0]
SIZES = {ord(code): size for code, size in zip("AcCsSiIfd", (1, 1, 1, 2, 2, 4, 4, 4, 8))}
INTEGERS = dict(zip(b"cCsSiI", "bBhHiI"))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def digest(data):
    return hashlib.sha256(data).digest()


def read(f, n):
    data = f.read(n)
    assert len(data) == n, "Incomplete BAM"
    return data


def uint(f):
    return struct.unpack("<I", read(f, 4))[0]


def binary_records(path):
    # Read concatenated BGZF members directly. BAM stores rq as a float32.
    # samtools rounds scalar and array floats on conversion to SAM.
    with gzip.open(path, "rb") as f:
        assert read(f, 4) == b"BAM\1"
        read(f, uint(f))
        for _ in range(uint(f)):
            read(f, uint(f) + 4)
        while size := f.read(4):
            block = read(f, struct.unpack("<I", size)[0])
            name_len = block[8]
            ncigar = struct.unpack_from("<H", block, 12)[0]
            length = struct.unpack_from("<I", block, 16)[0]
            offset = 32 + name_len + 4 * ncigar + (length + 1) // 2 + length
            tags, floats = {}, {}
            while offset < len(block):
                key = block[offset:offset + 2].decode("ascii")
                assert key not in tags, "Repeated BAM tag"
                kind = block[offset + 2]
                start = offset + 3
                value = None
                if kind in SIZES:
                    offset = start + SIZES[kind]
                    if kind in INTEGERS:
                        value = struct.unpack_from("<" + INTEGERS[kind], block, start)[0]
                    if kind == ord("f"):
                        value = struct.unpack_from("<f", block, start)[0]
                elif kind in b"HZ":
                    offset = block.index(b"\0", start) + 1
                elif kind == ord("B"):
                    count = struct.unpack_from("<I", block, start + 1)[0]
                    offset = start + 5 + count * SIZES[block[start]]
                else:
                    raise ValueError("Unsupported BAM auxiliary field type")
                if kind in b"fd" or kind == ord("B") and block[start] in b"fd":
                    floats[key] = digest(block[start - 1:offset])
                tags[key] = value
            assert offset == len(block), "Truncated auxiliary field"
            yield block[32:32 + name_len - 1], length, tags, floats


def metadata(samtools, bam):
    p = subprocess.run([samtools, "view", "-H", "--no-PG", bam], capture_output=True, timeout=60)
    assert p.returncode == 0, "samtools could not read the header"
    groups, versions = {}, set()
    for line in p.stdout.decode("utf8").splitlines():
        if not line.startswith(("@RG\t", "@PG\t")):
            continue
        kind, *fields = line.split("\t")
        row = dict(f.split(":", 1) for f in fields)
        assert len(fields) == len(row)
        if kind == "@RG":
            assert row["ID"] not in groups
            assert "READTYPE=CCS" in row["DS"].split(";")
            groups[row["ID"]] = row
        elif row.get("PN", row.get("ID", "")).lower() == "ccs":
            match = re.fullmatch(r"(\d+\.\d+\.\d+)(?:\s+.*)?", row["VN"])
            assert match, "Missing numeric CCS program version"
            versions.add(match[1])
    assert groups and len(versions) == 1, "Expected CCS read group and one CCS version"
    return groups, versions.pop()


def inspect(work, samtools, bam, edition, model):
    groups, version = metadata(samtools, bam)
    assert version == edition, "Wrong CCS version in BAM"
    movies = {g["PU"] for g in groups.values()}
    assert len(movies) == 1 and {g["PM"] for g in groups.values()} == {model}, "Wrong control platform or movie count"
    movie = movies.pop()
    canonical = hashlib.sha256()
    records, lengths, passes, molecules = [], [], [], set()
    hifi = hifi_bases = 0
    # Match raw and textual streams in lockstep. Keep only digests for the
    # per-record diagnostic comparison. Neither sequences nor names go to JSON.
    with tempfile.TemporaryFile(dir=work) as errors, subprocess.Popen(
            [samtools, "view", bam], cwd=work, stdout=subprocess.PIPE, stderr=errors) as view:
        for line, (name, n, tags, floats) in zip(view.stdout, binary_records(bam), strict=True):
            row = line.rstrip(b"\r\n").split(b"\t")
            assert len(row) >= 11 and row[0] == name and len(row[9]) == n > 0
            fixed, extra = row[:11], sorted(row[11:])
            aux = {item[:2].decode("ascii"): item for item in extra}
            assert len(aux) == len(extra) and aux.keys() == tags.keys()
            assert aux["RG"].startswith(b"RG:Z:") and aux["RG"][5:].decode("utf8") in groups
            assert "rq" in floats and isinstance(tags["rq"], float)
            assert isinstance(tags["np"], int) and isinstance(tags["zm"], int)
            lengths.append(n)
            passes.append(tags["np"])
            molecules.add(tags["zm"])
            if tags["rq"] >= HIFI:
                hifi += 1
                hifi_bases += n
            canonical.update(b"\t".join(fixed + extra) + b"\n")
            records.append((tuple(map(digest, fixed)), {key: (digest(raw), floats.get(key)) for key, raw in aux.items()}))
        assert view.wait(timeout=60) == 0, "samtools view failed"
    assert records, "Empty CCS control"
    expected = [movie, model, version, len(records), len(molecules), sum(lengths), hifi, hifi_bases,
                sum(passes), min(lengths), max(lengths), min(passes), max(passes)]
    group_hash = digest(json.dumps(groups, sort_keys=True).encode()).hex()
    return expected, records, dict(sam_sha256=canonical.hexdigest(), read_groups_sha256=group_hash)


def differences(original, generated):
    old, new = original[1], generated[1]
    counts = Counter()
    if len(old) != len(new):
        counts["unpaired_rows"] = abs(len(old) - len(new))
    for (left, ltags), (right, rtags) in zip(old, new):
        for key, a, b in zip(MANDATORY, left, right, strict=True):
            if a != b:
                counts[key] += 1
        for key in ltags.keys() | rtags.keys():
            if ltags.get(key) != rtags.get(key):
                counts["tag_" + key] += 1
    for key in ("read_groups_sha256", "sam_sha256"):
        if original[2][key] != generated[2][key]:
            counts[key] += 1
    return dict(counts)


def check_summary(directory, control):
    rows = (directory / "summary.tsv").read_text(encoding="utf8").splitlines()
    assert len(rows) == 2 and rows[0].split("\t") == SUMMARY, "Expected one summary row"
    got = rows[1].split("\t")
    want = list(map(str, control[0]))
    assert len(got) == len(want)
    wrong = [key for key, a, b in zip(SUMMARY, got, want, strict=True) if a != b]
    assert not wrong, ("Incorrect summary fields", wrong)
    # Omit movie names and any input paths from the published receipt.
    return dict(summary=dict(zip(SUMMARY[1:], control[0][1:], strict=True)), **control[2])


def invoke(root, tools, cases, name, operation, source, edition, code=0, exe=None):
    dest = root / name
    args = [tools["java"], "-jar", tools["jar"], "ccs", operation, "--input", source, "--edition", edition,
            "--out", dest, "--no-config", "--no-log"]
    if exe is not None:
        # Let Java terminate its child and remove staged files before our own deadline.
        args += ["--executable", exe, "--threads", "1", "--timeout-seconds", "1950"]
    proc = subprocess.run(args, cwd=root, capture_output=True, timeout=2100,
                          env={**os.environ, "TMPDIR": str(root), "OMP_NUM_THREADS": "1"})
    status = {0: "completed", 2: "failed", 3: "skipped"}[code]
    assert proc.returncode == code, (name, "unexpected exit", proc.returncode, "expected", code)
    info = json.loads((dest / "analysis-status.json").read_bytes())
    assert (info["status"], info["exit_code"]) == (status, code), (name, "status mismatch")
    if code:
        marker = "SKIP3" if code == 3 else "FAIL2"
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf8")
        assert marker in warnings, (name, "missing actionable warning", marker)
        assert not (dest / "summary.tsv").exists() and not any(dest.rglob("*.bam")), (name, "unexpected output")
    cases[name] = dict(operation=operation, edition=edition, status=status, exit_code=code)
    return dest


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for key in ("jar", "ccs", "subreads", "revio", "original", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a fresh JSON report path.")
    tools = dict(verifier=Path(__file__), jar=args.jar.resolve(strict=True), binary=args.ccs.resolve(strict=True))
    for key, name in (("java", args.java), ("samtools", "samtools")):
        exe = shutil.which(name)
        if not exe:
            raise SystemExit("Missing executable " + key)
        tools[key] = Path(exe).resolve(strict=True)
    inputs = {k: getattr(args, k).resolve(strict=True) for k in ("subreads", "revio", "original")}
    hashes = {key + "_sha256": sha(path) for key, path in tools.items()}
    data_hashes = {key: sha(path) for key, path in inputs.items()}
    revio, subreads, original = inputs["revio"], inputs["subreads"], inputs["original"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="ccs-check-") as tmp:
        root = Path(tmp)
        modern = inspect(root, tools["samtools"], revio, "7.0.0", "REVIO")
        assert len(modern[1]) == 128, "Expected a 128-record Revio control"
        old = inspect(root, tools["samtools"], original, "6.4.0", "SEQUELII")
        for name, source, edition, control in [("audit_revio", revio, "7.0.0", modern),
                                                ("audit_original", original, "6.4.0", old)]:
            dest = invoke(root, tools, cases, name, "audit", source, edition)
            cases[name].update(check_summary(dest, control))

        invoke(root, tools, cases, "on_instrument", "generate", subreads, "7.0.0", 3)
        invoke(root, tools, cases, "missing_binary", "generate", subreads, "6.4.0", 3, root / "missing-ccs")
        invoke(root, tools, cases, "missing_input", "audit", root / "missing.bam", "7.0.0", 3)
        invoke(root, tools, cases, "version_mismatch", "audit", revio, "6.4.0", 2)
        invoke(root, tools, cases, "raw_subreads", "audit", subreads, "7.0.0", 2)
        invoke(root, tools, cases, "wrong_binary", "generate", subreads, "6.4.0", 2, Path("/bin/true"))

        dest = invoke(root, tools, cases, "generate", "generate", subreads, "6.4.0", exe=tools["binary"])
        generated = inspect(root, tools["samtools"], dest / "reads.ccs.bam", "6.4.0", "SEQUELII")
        cases["generate"].update(check_summary(dest, generated))
        changes = differences(old, generated)

    assert data_hashes == {key: sha(path) for key, path in inputs.items()}, "A control changed during verification"
    assert hashes == {key + "_sha256": sha(path) for key, path in tools.items()}, "A tool changed during verification"
    report = dict(status="mismatch" if changes else "verified", cases=cases, inputs_sha256=data_hashes,
                  differences=changes, **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    if changes:
        raise SystemExit("CCS comparison failed. Review differing fields and tags in the JSON report.")


if __name__ == "__main__":
    main()
