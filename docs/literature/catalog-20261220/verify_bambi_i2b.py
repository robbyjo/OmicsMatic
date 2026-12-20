# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare direct Bambi i2b and the Java adapter on two synthetic run folders.

Linux, Python 3.12 standard library, samtools on PATH. One invocation per
Bambi binary. Exercises per-cycle BCL and BCL.gz with one lane and tile.
This does not test CBCL, real instrument data, or licensed BCL Convert.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile


EDITIONS = ("0.11.1", "0.11.2", "0.12.0", "0.12.1", "0.12.2", "0.13.1", "0.14.0")
# LOCS x,y, pass filter, template 1, index, template 2. Odd and even read
# lengths exercise nibble packing. N denotes a zero-quality no-call.
CLUSTERS = [
    (1.5, 2.25, True,  "ACGTN", "ACGT", "TACGCA"),
    (3.0, 4.75, False, "CCATT", "TGCA", "AGTACN"),
    (6.0, 7.50, True,  "NGCTA", "TGCA", "ACNTGA"),
    (8.0, 9.25, True,  "TTCGA", "ACGT", "GTGGCC"),
]
# Coordinates in SAM names, after the LOCS scale, offset and rounding.
COORDINATES = ("1015:1023", "1030:1048", "1060:1075", "1080:1093")


def qualities(i, sequence):
    return [0 if base == "N" else 20 + (j + 5 * i) % 22 for j, base in enumerate(sequence)]


def generate(root, compressed=False):
    """Create one fresh synthetic run beneath root. Return its Intensities path."""
    folder = Path(root).resolve() / ("SYNTH_GZ" if compressed else "SYNTH")
    folder.mkdir()
    intensities = folder / "Data" / "Intensities"
    calls = intensities / "BaseCalls"
    lane = calls / "L001"
    lane.mkdir(parents=True)
    (intensities / "L001").mkdir()
    (folder / "RunInfo.xml").write_text(
        '<RunInfo Version="4"><Run Id="SYNTH_17" Number="17">'
        '<Flowcell>TEST</Flowcell><Instrument>SYNTH</Instrument><Date>240101</Date>'
        '<Reads><Read Number="1" NumCycles="5" IsIndexedRead="N"/>'
        '<Read Number="2" NumCycles="4" IsIndexedRead="Y"/>'
        '<Read Number="3" NumCycles="6" IsIndexedRead="N"/></Reads>'
        '<FlowcellLayout LaneCount="1" SurfaceCount="1" SwathCount="1" TileCount="1">'
        '<TileSet TileNamingConvention="FourDigit"><Tiles><Tile>1_1101</Tile></Tiles></TileSet>'
        '</FlowcellLayout></Run></RunInfo>\n', encoding="ascii")
    (folder / "runParameters.xml").write_text(
        '<RunParameters><Setup><RunStartDate>240101</RunStartDate>'
        '<ApplicationName>Synthetic</ApplicationName><ApplicationVersion>1</ApplicationVersion>'
        '</Setup></RunParameters>\n', encoding="ascii")
    for directory, tag, name in [(intensities, "ImageAnalysis", "Synthetic"),
                                 (calls, "BaseCallAnalysis", "SyntheticCalls")]:
        (directory / "config.xml").write_text(
            f'<{tag}><Run><Software Name="{name}" Version="1"/>'
            '<RunParameters><RunFolderDate>240101</RunFolderDate><RunFolderId>17</RunFolderId>'
            '<Instrument>SYNTH</Instrument></RunParameters>'
            '<TileSelection><Lane Index="1"><Tile>1101</Tile></Lane></TileSelection>'
            f'</Run></{tag}>\n', encoding="ascii")

    n = len(CLUSTERS)
    locs = struct.pack("<IfI", 1, 1.0, n) + b"".join(struct.pack("<ff", x, y) for x, y, *_ in CLUSTERS)
    (intensities / "L001" / "s_1_1101.locs").write_bytes(locs)
    (lane / "s_1_1101.filter").write_bytes(struct.pack("<III", 0, 3, n) + bytes(c[2] for c in CLUSTERS))
    records = []
    for i, (_, _, _, r1, bc, r2) in enumerate(CLUSTERS):
        sequence = r1 + bc + r2
        records.append(bytes(4 * q + "ACGT".index(b) if q else 0
                             for b, q in zip(sequence, qualities(i, sequence), strict=True)))
    for i, values in enumerate(zip(*records, strict=True), 1):
        cycle = lane / f"C{i}.1"
        cycle.mkdir()
        payload = struct.pack("<I", n) + bytes(values)
        if compressed:
            (cycle / "s_1_1101.bcl.gz").write_bytes(gzip.compress(payload, mtime=0))
        else:
            (cycle / "s_1_1101.bcl").write_bytes(payload)
    return intensities


def expected(no_filter):
    rows = []
    for i, (_, _, passed, r1, bc, r2) in enumerate(CLUSTERS):
        if not passed and not no_filter:
            continue
        name = "SYNTH_17:1:1101:" + COORDINATES[i]
        q = "".join(chr(v + 33) for v in qualities(i, r1 + bc + r2))
        for flag, seq, qual in [(77, r1, q[:5]), (141, r2, q[9:])]:
            fields = [name, str(flag if passed else flag | 512), "*", "0", "0", "*", "*", "0", "0",
                      seq, qual, "RG:Z:1"]
            if flag == 77:
                fields += ["BC:Z:" + bc, "QT:Z:" + q[5:9]]
            rows.append("\t".join(fields))
    return rows


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def digest(lines):
    return hashlib.sha256("".join(line + "\n" for line in lines).encode()).hexdigest()


def fixture_hashes(folder):
    return {p.relative_to(folder).as_posix(): sha(p) for p in sorted(folder.rglob("*")) if p.is_file()}


def run(root, argv):
    p = subprocess.run(argv, cwd=root, capture_output=True, timeout=90,
                       env={**os.environ, "LC_ALL": "C", "OMP_NUM_THREADS": "1"})
    assert p.returncode == 0, (argv, p.returncode, p.stderr[-1200:], p.stdout[-500:])
    return p


def inspect(root, samtools, bam, version, folder, no_filter):
    # This is an unmapped BAM without reference sequences.
    run(root, [samtools, "quickcheck", "-u", bam])
    lines = run(root, [samtools, "view", "--no-PG", "-h", bam]).stdout.decode("ascii").splitlines()
    header, rows = [], []
    for line in lines:
        if not line.startswith("@"):
            rows.append(line)
            continue
        fields = line.split("\t")
        if fields[0] == "@PG" and "ID:bambi" in fields:
            assert "VN:" + version in fields, fields
            # Each invocation has its own destination path in the PG command.
            assert sum(f.startswith("CL:") for f in fields) == 1
            fields = [f for f in fields if not f.startswith("CL:")]
        header.append("\t".join(fields))
    read_groups = [line.split("\t") for line in header if line.startswith("@RG\t")]
    assert len(read_groups) == 1 and {"ID:1", "PL:ILLUMINA", "PU:" + folder.name + "_1",
                                     "DT:2024-01-01T00:00:00+0000"}.issubset(read_groups[0]), header
    assert any("ID:bambi" in line.split("\t") for line in header if line.startswith("@PG\t")), header
    assert rows == expected(no_filter), (bam.name, expected(no_filter), rows)
    return header, rows


def compare(root, paths, version, intensities, no_filter):
    folder = intensities.parent.parent
    case = folder.name.lower() + ("_all" if no_filter else "_pf")
    upstream = root / (case + ".bam")
    target = root / case
    direct = run(root, [paths["upstream"], "i2b", "-i", intensities, "-l", "1", "-o", upstream,
                        *(["--no-filter"] if no_filter else [])])
    assert not direct.stderr.strip(), (case, direct.stderr[-1200:])
    run(root, [paths["java"], "-jar", paths["jar"], "bambi", "i2b", "--intensities", intensities,
               "--lane", "1", "--edition", version, "--executable", paths["upstream"],
               "--out", target, "--no-config", "--no-log", *(["--no-filter", "true"] if no_filter else [])])
    status = json.loads((target / "analysis-status.json").read_bytes())
    assert status["status"] == "completed" and status["exit_code"] == 0, (case, status)
    assert (target / "WARNINGS.md").read_text(encoding="utf8").strip()
    adapter = target / "reads.bam"
    header, rows = inspect(root, paths["samtools"], upstream, version, folder, no_filter)
    other = inspect(root, paths["samtools"], adapter, version, folder, no_filter)
    assert (header, rows) == other, (case, header, other[0])
    return case, dict(status="completed", exit_code=0, no_filter=no_filter, records=len(rows),
                      failed_filter_records=sum(bool(int(r.split("\t")[1]) & 512) for r in rows),
                      records_sha256=digest(rows), header_excluding_command_sha256=digest(header),
                      upstream_bam_sha256=sha(upstream), adapter_bam_sha256=sha(adapter))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--version", required=True, choices=EDITIONS)
    for key in ("jar", "upstream", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new JSON report path.")
    paths = dict(verifier=Path(__file__), jar=args.jar.resolve(strict=True),
                 upstream=args.upstream.resolve(strict=True))
    for key, command in [("java", args.java), ("samtools", "samtools")]:
        found = shutil.which(command)
        if not found:
            raise SystemExit("Missing executable " + key)
        paths[key] = Path(found).resolve()
    hashes = {k + "_sha256": sha(v) for k, v in paths.items()}
    cases, inputs = {}, {}
    with tempfile.TemporaryDirectory(prefix="bambi-i2b-") as tmp:
        root = Path(tmp)
        version = run(root, [paths["upstream"], "--version-only"]).stdout.decode("ascii").strip()
        assert version.startswith(args.version + "+htslib-"), version
        for compressed in (False, True):
            intensities = generate(root, compressed)
            folder = intensities.parent.parent
            inputs[folder.name] = fixture_hashes(folder)
            for no_filter in (False, True):
                name, evidence = compare(root, paths, args.version, intensities, no_filter)
                cases[name] = evidence
                assert fixture_hashes(folder) == inputs[folder.name], "Run folder changed"
    assert hashes == {k + "_sha256": sha(v) for k, v in paths.items()}, "Verification input changed"
    report = dict(status="verified", edition=args.version, runtime=version, cases=cases,
                  run_folders_sha256=inputs, **hashes)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
