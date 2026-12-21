# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native protein-group FDR on the retained P144 export. Offline, Python 3.12+."""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from decimal import Decimal, DecimalException, localcontext
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


MANIFEST = Path(__file__).resolve().parents[3] / "docs/literature/maxquant-tmt/sources.json"
FILES = ("article.xml", "parameters.txt", "mqpar.xml", "proteinGroups.txt")
CURVE = ("score block_targets block_decoys targets decoys raw_ratio estimated_fdr "
         "q_value passes reported_match").split()
GROUPS = ("id score reverse contaminant site_only reported_q block_ratio q_value "
          "end_match reported_match selected").split()


def require(ok, problem):
    if not ok:
        raise ValueError(problem)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def references(folder):
    spec = json.loads(MANIFEST.read_text(encoding="utf-8"))
    require((spec["paper"], spec["accession"], spec["version"]) == ("P144", "PXD057390", "1.6.14.0"),
            "Unexpected P144 source manifest")
    pins = {}
    for name in FILES:
        path = folder / name
        ref = spec["files"][name]
        require(path.stat().st_size == ref["bytes"] and digest(path) == ref["sha256"],
                f"{name} differs from the pinned P144 file. Restore the original before retrying.")
        pins[name] = ref["sha256"]
    return pins


def settings(folder):
    # Verify settings in both machine-readable records and the study methods.
    article = ET.parse(folder / "article.xml")
    phrases = ("MaxQuant software", "1.6.14.0", "proteinGroups.txt",
               "peptide, protein and site false discovery rate (FDR) was set to 1%")
    paragraphs = (" ".join("".join(p.itertext()).split()) for p in article.iter("p"))
    require(any(all(term in p for term in phrases) for p in paragraphs), "Check the P144 Methods")
    params = ET.parse(folder / "mqpar.xml")
    with (folder / "parameters.txt").open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))
    keys = (("Version", "maxQuantVersion", "1.6.14.0"),
            ("Protein FDR", "proteinFdr", "0.01"),
            ("PSM FDR", "peptideFdr", "0.01"),
            ("Site FDR", "siteFdr", "0.01"),
            ("Decoy mode", "decoyMode", "revert"),
            ("Razor protein FDR", "razorProteinFdr", "True"),
            ("Include contaminants", "includeContaminants", "True"))
    result = {}
    for label, key, expected in keys:
        found = [row[1:] for row in records if row and row[0] == label]
        require(found and all(values == [expected] for values in found),
                f"Unexpected parameters.txt setting for {label}")
        require([e.text for e in params.findall(key)] == [expected], f"Unexpected mqpar.xml {key}")
        result[key] = expected
    return result


@dataclass(frozen=True)
class Group:
    id: str
    score: Decimal
    reverse: bool
    contaminant: bool
    site: bool
    reported: Decimal


def load_groups(path):
    flags = ("Reverse", "Potential contaminant", "Only identified by site")
    groups = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            require(all(row[k] in ("", "+") for k in flags), "Unexpected group flag")
            groups.append(Group(row["id"], Decimal(row["Score"]), *(row[k] == "+" for k in flags),
                                Decimal(row["Q-value"])))
    require(len(groups) == len({g.id for g in groups}) == 9280, "Expected 9,280 distinct P144 groups")
    return groups


def rounded(decoys, targets):
    with localcontext() as ctx:
        ctx.prec = 5
        return Decimal(decoys) / Decimal(targets) if targets else None


def check_order(rows, targets, decoys):
    """Compare multisets, preserving the pairing of each published Q with its flag.

    Enumerate placements of reverse hits, not permutations of protein labels.
    One common order must explain the entire block, including end-matching ties.
    """
    observed = Counter((g.reverse, g.reported) for g in rows)
    n = len(rows)
    for positions in combinations(range(n), sum(g.reverse for g in rows)):
        reverse_at = set(positions)
        t, d = targets, decoys
        predicted = Counter()
        for i in range(n):
            reverse = i in reverse_at
            d += reverse
            t += not reverse
            predicted[reverse, rounded(d, t)] += 1
        if predicted == observed:
            return
    raise ValueError(f"No common order explains the published Q-values at score {rows[0].score}")


@dataclass(frozen=True)
class Block:
    score: Decimal
    targets: int
    decoys: int
    total_t: int
    total_d: int
    match: str


def score_blocks(groups):
    bins = defaultdict(list)
    for group in groups:
        if not group.site:
            bins[group.score].append(group)
    blocks = []
    t = d = 0
    for score, rows in sorted(bins.items(), reverse=True):
        check_order(rows, t, d)
        decoys = sum(g.reverse for g in rows)
        targets = len(rows) - decoys
        t += targets
        d += decoys
        expected = rounded(d, t)
        match = "EXACT" if all(g.reported == expected for g in rows) else "WITHIN_TIE"
        blocks.append(Block(score, targets, decoys, t, d, match))
    return blocks


def estimates(blocks, plus_one):
    # Rational arithmetic keeps the threshold decision independent of double rounding.
    result = {}
    best = Fraction(1)
    for block in reversed(blocks):
        t, d = block.total_t, block.total_d
        raw = Fraction(d, t) if t else None
        estimate = Fraction(d + plus_one, t) if t else None
        if estimate is not None:
            best = min(best, estimate)
        result[block.score] = (block, raw, estimate, best)
    return result


def verify_table(path, header, expected):
    """Require the full header and every output cell in the expected order."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows, None) == header, f"Unexpected {path.name} header")
        for n, (row, reference) in enumerate(zip(rows, expected, strict=True), 2):
            for key, value, target in zip(header, row, reference, strict=True):
                if target is None:
                    same = value == "NA"
                elif isinstance(target, Fraction):
                    same = math.isclose(float(value), float(target), rel_tol=2e-14)
                elif isinstance(target, Decimal):
                    same = Decimal(value) == target
                else:
                    same = value == str(target)
                require(same, f"{path.name} line {n}, {key}: expected {target}, got {value}")


def verify_selected(source, selected, retained):
    # Retain every original field, including empty cells, and the original file order.
    with source.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows)
        key = header.index("id")
        verify_table(selected, header, (row for row in rows if row[key] in retained))
        return len(retained) * len(header)


def compare(folder, source, groups, blocks, threshold, plus_one):
    by_score = estimates(blocks, plus_one)
    curve = []
    for b in blocks:
        _, raw, estimate, q = by_score[b.score]
        curve.append((b.score, b.targets, b.decoys, b.total_t, b.total_d,
                      raw, estimate, q, int(q <= threshold), b.match))
    verify_table(folder / "curve.tsv", CURVE, curve)

    rows, retained = [], set()
    mismatches = 0
    for g in groups:
        if g.site:
            raw = q = end_match = None
            match, keep = "SITE_ONLY", False
        else:
            b, raw, _, q = by_score[g.score]
            end_match = int(rounded(b.total_d, b.total_t) == g.reported)
            mismatches += 1 - end_match
            match = b.match
            keep = not (g.reverse or g.contaminant) and q <= threshold
        if keep:
            retained.add(g.id)
        rows.append((g.id, g.score, int(g.reverse), int(g.contaminant), int(g.site), g.reported,
                     raw, q, end_match, match, int(keep)))
    verify_table(folder / "groups.tsv", GROUPS, rows)
    cells = verify_selected(source, folder / "selected.tsv", retained)
    return {
        "fdr": float(threshold), "plus_one": plus_one, "groups": len(groups),
        "site_only": sum(g.site for g in groups), "contaminants": sum(g.contaminant for g in groups),
        "targets": blocks[-1].total_t, "decoys": blocks[-1].total_d,
        "score_blocks": len(blocks), "tied_blocks": sum(b.targets + b.decoys > 1 for b in blocks),
        "reported_match_blocks": dict(Counter(b.match for b in blocks)),
        "rows_different_at_block_end": mismatches,
        "passing_blocks": sum(q <= threshold for b, raw, estimate, q in by_score.values()),
        "selected": len(retained), "selected_cells_checked": cells,
    }


def verify(args):
    if args.out.exists():
        raise FileExistsError("Choose a new --out JSON file")
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError("Supply an executable --java path")
    java = Path(java).resolve()
    jar = args.jar.resolve(strict=True)
    jar_hash = digest(jar)
    refs = args.refs.resolve(strict=True)
    pins = references(refs)
    config = settings(refs)
    source = refs / "proteinGroups.txt"
    groups = load_groups(source)
    blocks = score_blocks(groups)
    cases = {}
    baseline = Fraction(config["proteinFdr"])
    profiles = (("default", baseline, False, []),
                ("plus_one", baseline, True, ["--plus-one", "yes"]),
                ("stricter", Fraction(1, 200), False, ["--fdr", "0.005"]))
    with tempfile.TemporaryDirectory(prefix="protein-fdr-", dir=args.out.resolve().parent) as tmp:
        for name, threshold, plus_one, options in profiles:
            folder = Path(tmp) / name
            cmd = [java, "-jar", jar, "protein-groups", "fdr", "--input", source, "--out", folder,
                   *options, "--no-config", "--no-log"]
            subprocess.run(cmd, cwd=tmp, check=True, timeout=600)
            for filename in ("curve.tsv", "groups.tsv", "selected.tsv"):
                require((folder / filename).is_file(), f"Missing {name} output {filename}")
            cases[name] = compare(folder, source, groups, blocks, threshold, plus_one)
    require(references(refs) == pins and digest(jar) == jar_hash,
            "A source file or the JAR changed during verification")
    return {
        "status": "PASS", "paper": "P144", "accession": "PXD057390",
        "jar_sha256": jar_hash, "source_sha256": pins, "settings": config,
        "reported_significant_digits": 5, "cases": cases,
        "warnings": [
            "Licensed MaxQuant execution was skipped. Only retained export rows were tested.",
            "A feasible order within a score tie does not establish the original internal ordering.",
            "The selected rows still need the study's unique peptide and quantification filters.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        report = verify(args)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore missing files or paths and retry. {exc}", file=sys.stderr)
        return 3
    except (ValueError, OSError, DecimalException, csv.Error, ET.ParseError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check P144 inputs, Java diagnostics and output tables. {exc}", file=sys.stderr)
        return 2
    print(f"PASS. Three P144 protein-group checks. MaxQuant execution skipped. See {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
