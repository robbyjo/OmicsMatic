"""Compare native gland density tests with stats::t.test on the pinned R046 table."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

from tissue_check import fetch, require, sha, read, run

FILES = {
    "regions.csv": "01fa4cde840cc380c4f5ebc538328560b90cae4a20acb93e093d0874d0bd3867",
    "3_compare_T_cells_R.ipynb": "fff5b7e83decfc089bb4be4b67b41aa36e0939579225812565460d47ec73c606",
}
KEYS = ("scope", "image", "phenotype", "method")


def indexed(rows):
    data = {tuple(row[k] for k in KEYS): row for row in rows}
    require(len(data) == len(rows), "Duplicate comparison key")
    return data


def check(args):
    require(not args.out.exists(), "Choose a new --out directory")
    if not args.jar.is_file():
        raise FileNotFoundError("Supply the built JAR with --jar")
    for filename, digest in FILES.items():
        path = args.sources / filename
        if args.download and not path.exists():
            fetch(path, digest)
        if not path.is_file():
            raise FileNotFoundError(f"Restore {path} or pass --download where allowed")
        require(sha(path) == digest, f"Check the original {filename} and its version")
    table, notebook = [args.sources / name for name in FILES]
    cells = json.loads(notebook.read_text("utf8"))["cells"]
    source = ["".join(c["source"]) for c in cells]
    require([i for i, s in enumerate(source) if "stat_compare_means(" in s] == [15, 17, 18, 46, 48],
            "The plotting cells changed")
    with table.open(encoding="utf-8-sig", newline="") as f:
        regions = list(csv.DictReader(f))
    images = {r["image_name"] for r in regions}
    names = [x for x in images if x in source[17] and x in source[48]]
    require(len(images) == 6 and len(names) == 1 and len(regions) == 187, "Check the six image names")
    args.out.mkdir(parents=True)
    expected = args.out / "control.tsv"
    control = Path(__file__).with_name("check_gland_density.R")
    run([args.rscript, "--vanilla", control, table, expected])
    dest = args.out / "native"
    run([args.java, "-jar", args.jar, "gland-roi", "density", "--format", "r046",
         "--input", table, "--exclude-image", names[0], "--out", dest, "--no-config"])
    obs = indexed(read(dest / "results.tsv"))
    ref = indexed(read(expected))
    skips = indexed(read(dest / "skipped.tsv"))
    require(len(obs) == 70 and obs.keys() == ref.keys(), "Check comparison panels")
    require(len(skips) == 9 and skips.keys() == {k for k, row in ref.items() if row["status"] == "skipped"},
            "Check skipped comparisons")
    require("SKIPPED 9" in (dest / "WARNINGS.md").read_text("utf8"), "Missing warning")
    errors = {}
    numbers = 0
    for k, r in ref.items():
        a = obs[k]
        require(a.keys() == r.keys(), "Unexpected comparison columns")
        for field in r.keys() - set(KEYS):
            if field in ("status", "n_control", "n_muc6") or r[field] == "NA":
                require(r[field] == a[field], f"Different {k} {field}")
            else:
                u, v = float(a[field]), float(r[field])
                require(math.isfinite(u) and math.isclose(u, v, rel_tol=2e-10, abs_tol=2e-14),
                        f"Different {k} {field} {u} vs {v}")
                errors[field] = max(errors.get(field, 0), abs(u-v))
                numbers += 1
    dens = read(dest / "densities.tsv")
    means = read(dest / "image-means.tsv")
    by_key = {(r["image_name"], r["roi_id"]): r for r in regions}
    groups = {}
    seen = set()
    require(len(dens) == 1309 and len(means) == 84, "Incomplete audit tables")
    for d in dens:
        raw = by_key[d["image"], d["gland"]]
        name = d["phenotype"]
        keys = [c for c in raw if c.startswith("counts_")]
        verified = [c for c in keys if c.startswith(("counts_CD3+ CD4+", "counts_CD3+ CD8+", "counts_CD3+ TCRgd+"))]
        cols = keys if name == "cell_all" else verified if name == "Tcell_all" else ["counts_" + name]
        group = "control" if "control" in raw["Text"] else "MUC6+"
        n = sum(int(raw[c]) for c in cols)
        val = n / float(raw["area_um2"])
        require(int(d["count"]) == n and d["group"] == group and float(d["density"]) == val, "Gland mismatch")
        groups.setdefault((d["image"], group, name), []).append(val)
        seen.add((d["image"], d["gland"], name))
    require(len(seen) == len(dens), "Repeated densities")
    for m in means:
        values = groups.pop((m["image"], m["group"], m["phenotype"]))
        require(len(values) == int(m["glands"]) and
                math.isclose(math.fsum(values)/len(values), float(m["mean_density"]), rel_tol=1e-13),
                "Image means differ")
    require(not groups, "Incomplete means")
    return dict(pins=FILES, reference=sha(control), verifier=sha(Path(__file__)), source_r=cells_version(notebook),
                glands=187, images=6, phenotypes=7, density_rows=len(dens), image_means=len(means),
                excluded_image=names[0], complete=61, skipped=9, singleton=7, zero_variance=2,
                max_abs_errors=dict(sorted(errors.items())), numerical_checks=numbers,
                tcell_all_p={k[0]+"_"+k[3]: float(v["p"]) for k, v in obs.items()
                             if k[2] == "Tcell_all" and k[0] != "by_image"},
                outputs={p.name: sha(p) for p in sorted(dest.glob("*.tsv"))})


def cells_version(path):
    return json.loads(path.read_text("utf8"))["metadata"]["language_info"]["version"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["sources", "out", "jar"]:
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        report = check(args)
        (args.out / "comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
        print("PASS. Review native/skipped.tsv for nine unavailable tests. No plot rendering was checked.")
    except FileNotFoundError as exc:
        print("SKIP3.", exc, file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        print("FAIL2.", exc, "Check inputs and settings, then retry with a new --out.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
