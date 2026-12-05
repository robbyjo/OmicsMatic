"""Compare directly executed LAVA point estimates to the rendering in its exact release."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def read_tsv(path):
    with path.open(encoding="utf-8") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def printed_table(lines, start):
    """Read one knitr data-frame print, including a possible continuation block."""
    result = {}
    columns = []
    for line in lines[start:]:
        if not line.startswith("#> "):
            break
        values = line[3:].split()
        if values[0].isdigit():
            index, *row = values
            if len(row) != len(columns):
                raise ValueError("changed printed output layout")
            result.setdefault(index, {}).update(zip(columns, row))
        else:
            columns = values
    return list(result.values())


def check(source, work):
    readme = source / "README.md"
    lines = readme.read_text().splitlines()
    univ_lines = [i for i, line in enumerate(lines) if line == "run.univ(locus)"]
    bivar_line = lines.index("run.bivar(locus)")
    u = read_tsv(work / "direct-all/univariate.tsv")
    b = read_tsv(work / "direct-all/bivariate.tsv")
    strict = read_tsv(work / "direct-screened/bivariate.tsv")
    if len(univ_lines) != 2 or len(u) != 6 or len(b) != 6:
        raise ValueError("unexpected control size")
    exact = {"h2.obs": 0, "univariate_p": 0, "rho": 0, "r2": 0}
    for locus, i in zip(("100","266"), univ_lines):
        printed = {row["phen"]: row for row in printed_table(lines, i+1)}
        for row in u:
            if row["locus"] == locus:
                for col, count in (("h2.obs","h2.obs"), ("p","univariate_p")):
                    if float(row[col]) != float(printed[row["phen"]][col]):
                        raise ValueError(f"published {col} did not match: {locus} {row['phen']}")
                    exact[count] += 1
    printed = {(row["phen1"], row["phen2"]): row for row in printed_table(lines, bivar_line+1)}
    deltas = {col: [] for col in ("rho.lower","rho.upper","r2.lower","r2.upper","p")}
    for row in b:
        if row["locus"] == "266":
            ref = printed[row["phen1"], row["phen2"]]
            for col in ("rho","r2"):
                if float(ref[col]) != float(row[col]):
                    raise ValueError(f"published {col} mismatch")
                exact[col] += 1
            for col in deltas:
                deltas[col].append(abs(float(ref[col]) - float(row[col])))
    if list(exact.values()) != [6, 6, 3, 3]:
        raise ValueError(f"incomplete published comparison: {exact}")
    expected = [("266", "neuro", "bmi")]
    if [(r["locus"], r["phen1"], r["phen2"]) for r in strict] != expected:
        raise ValueError("unexpected result of original strict univariate gate")
    return {"version": "0.1.0", "commit": "6f993a3ca3a3708e6237bd2835449282ee65b901",
            "released_readme_sha256": hashlib.sha256(readme.read_bytes()).hexdigest(),
            "primary_source": "https://github.com/josefin-werme/LAVA/blob/6f993a3ca3a3708e6237bd2835449282ee65b901/README.md",
            "example_loci": [100,266], "reference_and_matched_snps": read_tsv(work / "direct-all/metadata.tsv"),
            "published_deterministic_values_equal": exact, "all_pairs": len(b),
            "strict_pairs": len(strict), "strict_threshold": 1e-8, "strict_pairs_retained": expected,
            "max_abs_difference_vs_unseeded_readme": {k:max(v) for k,v in deltas.items()},
            "interpretation": "The original README displays six-significant-digit deterministic estimates. Monte Carlo confidence limits and bivariate P vary by seed. The strict screen is evaluated on original univariate P."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    a = p.parse_args()
    (a.work / "RELEASED-VIGNETTE.json").write_text(json.dumps(check(a.source, a.work), indent=2) + "\n")
