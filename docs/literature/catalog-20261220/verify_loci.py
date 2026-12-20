# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent R047 locus checks on prepared summary statistics. Python 3.11+, standard library."""
import argparse
import hashlib
import json
import random
import subprocess
import tempfile
from collections import Counter
from decimal import Decimal
from pathlib import Path


FIELDS = "trait chrom pos id p"
LOCI = FIELDS + " first_pos last_pos leads significant"
DECISIONS = FIELDS + " status lead_pos lead_id lead_p top_pos top_id top_p"
SEED = 470208
EXAMPLE = ("H26", "1", "47417015", "1:47417015:GC:G", "6.17e-9")


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def key(row):
    return Decimal(row[4]), int(row[2]), row[3]


def reference(rows):
    """Exhaustive minimum selection, then connected components on the lead graph."""
    groups = {}
    for row in rows:
        groups.setdefault(row[:2], [])
        if Decimal(row[4]) < Decimal("5e-8"):
            groups[row[:2]].append(row)
    owner = {}
    top = {}
    loci = []
    ties = []
    for group, candidates in groups.items():
        sizes = Counter(Decimal(r[4]) for r in candidates)
        ties.extend(n for n in sizes.values() if n > 1)
        remaining = set(candidates)
        weight = {}
        while remaining:
            lead = min(remaining, key=key)
            covered = {r for r in remaining if abs(int(r[2]) - int(lead[2])) <= 500_000}
            for row in covered:
                owner[row] = lead
            weight[lead] = len(covered)
            remaining -= covered

        # A chain may connect leads whose two endpoints exceed the merge distance.
        unseen = set(weight)
        while unseen:
            first = min(unseen, key=lambda r: int(r[2]))
            unseen.remove(first)
            component = {first}
            todo = [first]
            while todo:
                current = todo.pop()
                adjacent = {r for r in unseen if abs(int(r[2]) - int(current[2])) <= 1_000_000}
                component.update(adjacent)
                todo.extend(adjacent)
                unseen -= adjacent
            hit = min(component, key=key)
            for row in component:
                top[row] = hit
            ends = [int(r[2]) for r in component]
            loci.append(group + triple(hit) + (str(min(ends)), str(max(ends)), str(len(component)),
                                               str(sum(weight[r] for r in component))))

    decisions = []
    for row in rows:
        if row not in owner:
            decisions.append(row + ("not_significant",) + ("",) * 6)
            continue
        lead = owner[row]
        hit = top[lead]
        status = "suppressed" if row != lead else "merged_lead" if lead != hit else "top_hit"
        decisions.append(row + (status,) + triple(lead) + triple(hit))
    summary = dict(input_rows=len(rows), groups=len(groups), significant=len(owner),
                   not_significant=len(rows) - len(owner), leads=len(top), suppressed=len(owner) - len(top),
                   merged_leads=len(top) - len(loci), loci=len(loci), tied_p_groups=len(ties),
                   tied_p_rows=sum(ties), zero_p=sum(Decimal(r[4]) == 0 for r in rows))
    return loci, decisions, summary


def triple(row):
    return str(int(row[2])), row[3], row[4]


def fixtures():
    # MOESM1 paragraph 278, Fig. S4 gives a single example. Its neighbours are
    # unavailable here. All other rows are synthetic controls.
    rows = [EXAMPLE,
            ("chain", "1", "1", "first", "3e-9"),
            ("chain", "1", "500001", "edge", "4e-9"),
            ("chain", "1", "1000001", "bridge", "2e-9"),
            ("chain", "1", "2000001", "best", "1e-9"),
            ("chain", "1", "3000002", "split", "0"),
            ("chain", "1", "3500003", "tie", "0.0"),
            ("chain", "01", "1", "first", "3e-9"),
            ("Chain", "1", "1", "first", "3e-9"),
            ("tie", "X", "000100", "z", "2e-10"),
            ("tie", "X", "000100", "a", "2.00E-10"),
            ("tie", "X", "101", "A", "0.2e-9"),
            ("tie", "X", "800100", "B", "2e-10"),
            ("near", "chr1", "1", "below", "4.99999999999999999999e-8"),
            ("near", "chr1", "2", "at", "5.0e-8"),
            ("near", "chr1", "3", "above", "5.00000000000000000001e-8"),
            ("near", "chr1", "4000000", "smaller", "1.00000000000000000001e-12"),
            ("near", "chr1", "3999999", "larger", "1.00000000000000000002e-12"),
            ("high", "2", "9223372036854775807", "max", "1e-330"),
            ("high", "2", "9223372036854275807", "left", "1e-300"),
            ("high", "2", "1", "start", "1e-300"),
            ("low", "1", "1", "absent", "1")]
    rng = random.Random(SEED)
    for i in range(300):
        group = rng.choice(("trait α", "height", "weight"))
        chrom = rng.choice(("1", "chr1", "X"))
        pos = str(rng.randint(1, 22_000_000))
        p = f"{rng.randint(1, 9)}e-{rng.randint(7, 13)}"
        rows.append((group, chrom, pos, f"v{i}", p))
    ordered = sorted(rows, key=lambda r: (r[:2], int(r[2]), r[3]))
    rng.shuffle(rows)
    return ordered, rows


def table(path, header):
    lines = path.read_text(encoding="utf8").splitlines()
    assert lines and lines[0] == "\t".join(header.split()), (path.name, lines[:1])
    return [tuple(s.split("\t")) for s in lines[1:]]


def check(name, command, root, rows, status, code=0):
    dest = root / name
    src = root / (name + ".tsv")
    result = dict(status=status, exit_code=code)
    if rows is not None:
        src.write_bytes(("\t".join(FIELDS.split()) + "\n" + "".join("\t".join(r) + "\n" for r in rows)).encode())
        result["input_sha256"] = checksum(src)
    run = subprocess.run([*command, "--input", src, "--out", dest, "--no-config", "--no-log"],
                         cwd=root, capture_output=True, timeout=60)
    assert run.returncode == code, (name, run.returncode, run.stderr[-600:])
    assert json.loads((dest / "analysis-status.json").read_bytes()) == {"status": status, "exit_code": code}
    manifest = (dest / "manifest.yaml").read_text(encoding="utf8")
    assert "analysis_status: " + status in manifest.splitlines(), name
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf8")
    assert status in warnings, name
    if rows is not None:
        assert checksum(src) == result["input_sha256"], name
    if code:
        token = {2: "FAIL2", 3: "SKIP3"}[code]
        assert token in warnings and token.encode() in run.stderr, name
        assert not list(dest.glob("*.tsv")), name
        return result

    expected_loci, expected_rows, expected_summary = reference(rows)
    assert "input_sha256: " + result["input_sha256"] in manifest, name
    assert "study: R047" in manifest and "suppression_bp: 500000" in manifest and "merge_bp: 1000000" in manifest
    assert any(s.startswith("p_strictly_below: ") and "5e-8" in s for s in manifest.splitlines())
    assert ("loci: " + str(len(expected_loci))) in manifest.splitlines()
    for filename, header, expected in [("loci.tsv", LOCI, expected_loci), ("decisions.tsv", DECISIONS, expected_rows)]:
        actual = table(dest / filename, header)
        assert len(actual) == len(expected), (name, filename, len(actual), len(expected))
        for i, (got, want) in enumerate(zip(actual, expected), 1):
            assert got == want, (name, filename, i, got, want)
        result[filename + "_sha256"] = checksum(dest / filename)
    summary = table(dest / "summary.tsv", "metric value")
    assert len(summary) == len(expected_summary)
    assert {k: int(v) for k, v in summary} == expected_summary, (name, summary, expected_summary)
    result["summary"] = expected_summary
    for token, required in [("NO_RESULT", not expected_loci), ("tied", expected_summary["tied_p_rows"]),
                            ("p=0", expected_summary["zero_p"])]:
        if required:
            assert token in warnings and token.encode() in run.stderr, (name, token)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    command = [args.java, "-jar", jar, "ukb-loci"]
    ordered, shuffled = fixtures()
    cases = {}
    with tempfile.TemporaryDirectory(prefix="r047-loci-") as tmp:
        root = Path(tmp)
        cases["ordered"] = check("ordered", command, root, ordered, "completed")
        cases["shuffled"] = check("shuffled", command, root, shuffled, "completed")
        for name, header in [("loci.tsv", LOCI), ("decisions.tsv", DECISIONS)]:
            assert sorted(table(root / "ordered" / name, header)) == sorted(table(root / "shuffled" / name, header))
        hits = table(root / "ordered" / "loci.tsv", LOCI)
        assert EXAMPLE + ("47417015", "47417015", "1", "1") in hits
        assert ("chain", "1", "2000001", "best", "1e-9", "1", "2000001", "3", "4") in hits
        cases["empty"] = check("empty", command, root, [], "NO_RESULT")
        null = [r for r in ordered if Decimal(r[4]) >= Decimal("5e-8")]
        cases["null"] = check("null", command, root, null, "NO_RESULT")
        cases["invalid"] = check("invalid", command, root, [EXAMPLE, ("x", "X", "2", "a", "NaN")], "failed", 2)
        duplicates = [("x", "X", "02", "same", "1"), ("x", "X", "2", "same", "0.9")]
        cases["duplicate"] = check("duplicate", command, root, duplicates, "failed", 2)
        cases["missing"] = check("missing", command, root, None, "skipped", 3)
    report = dict(status="verified", jar_sha256=checksum(jar), verifier_sha256=checksum(Path(__file__)),
                  source="PMC12443626.1, Supplementary Information, paragraphs 208 and 278",
                  scope="Synthetic controls plus the isolated H26 example. Original neighborhood unavailable.",
                  seed=SEED, randomized_rows=300, cases=cases)
    with args.out.open("x", encoding="utf8") as target:
        json.dump(report, target, indent=2, sort_keys=True)
        target.write("\n")


if __name__ == "__main__":
    main()
