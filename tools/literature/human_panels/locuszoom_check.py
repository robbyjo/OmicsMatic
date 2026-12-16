#!/usr/bin/env python3
"""Verify three native LocusZoom panels from published GWAS summary ranges.

Use Python 3.10+ and the full OmicsMatic CLI. The optional hg19 track comparison
uses local UCSC JSON slices. Original LocusZoom comparisons run separately.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from xml.etree import ElementTree as ET

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from locuszoom_study_prepare import PANELS, prepare
import locuszoom_tracks as tracks


class Unavailable(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def study_sources(args, temp):
    metadata = TOOLS.parents[1] / "docs/literature/locuszoom/STUDY-REFERENCES.json"
    members = json.loads(metadata.read_text(encoding="utf-8"))["new"]["members"]
    folder = args.sources or temp
    for filename, *_ in PANELS.values():
        spec = members[filename]
        path = folder / filename
        if args.download:
            # Only the pinned prefix through the right flank is needed.
            size = spec["bytes"]
            req = urllib.request.Request(spec["url"], headers={"Range": f"bytes=0-{size - 1}"})
            try:
                with urllib.request.urlopen(req, timeout=90) as response:
                    payload = response.read(size)
            except OSError as exc:
                raise Unavailable(f"Could not fetch {filename}. Use --sources with pinned inputs. {exc}") from exc
            path.write_bytes(payload)
        if not path.is_file():
            raise Unavailable(f"Supply {path} or use --download.")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == spec["sha256"],
                f"Unexpected SHA-256 for {filename}. Restore the pinned range and check the source release.")
    return prepare(folder, args.out / "panels")


def check_points(root, name, panel):
    source = rows(root / "panels" / name / "region.tsv")
    dest = root / "native" / name
    plotted = rows(dest / "points.tsv")
    require(len(plotted) == len(source) == panel["sites"], f"Row count differs for {name}")
    error = 0.0
    for r, p in zip(source, plotted):
        require(all(r[k] == p[k] for k in ("variant", "chromosome", "position")),
                f"Source ID or coordinates changed for {name}")
        require(float(r["p"]) == float(p["input_value"]), f"P value changed for {name}")
        score = float(p["neg_log10_p"])
        require(math.isfinite(score), f"Non-finite score for {name}")
        error = max(error, abs(score + math.log10(float(r["p"]))))
    require(error < 1e-10, f"Incorrect log scale for {name}")
    marks = [x for x in ET.parse(dest / "region.svg").iter() if "data-variant" in x.attrib]
    require(Counter(x.get("data-variant") for x in marks) == Counter(r["variant"] for r in source),
            f"SVG marker membership changed for {name}")
    leads = [x.get("data-variant") for x in marks if x.get("class") == "lead"]
    require(leads == [panel["lead"]] == [r["variant"] for r in plotted if r["is_lead"].lower() == "true"],
            f"Unexpected lead for {name}")
    return {"allele_records": len(plotted), "positions": panel["positions"], "lead": panel["lead"],
            "lead_p": panel["lead_p"], "max_abs_neglog10_error": error}


def verify(args):
    def run(dest, options, expected=0, warning=None):
        cmd = ["java", "-jar", str(args.jar), "locuszoom", "plot", "--build", "hg19",
               "--no-log", "--no-config", "--out", str(dest), *map(str, options)]
        p = subprocess.run(cmd, capture_output=True, text=True, errors="replace", timeout=180)
        if p.returncode == 3 and expected != 3:
            raise Unavailable(p.stderr)
        require(p.returncode == expected, f"{dest.name} exit {p.returncode}, expected {expected}. {p.stderr}")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["exit_code"] == expected, f"Incorrect status for {dest.name}")
        if warning:
            notes = (dest / "WARNINGS.md").read_text(encoding="utf-8")
            require(warning in notes and warning in p.stderr, f"Missing diagnostic for {dest.name}")
        if expected:
            require(not any((dest / n).exists() for n in ("points.tsv", "region.svg")),
                    f"{dest.name} left partial products")

    root = args.out
    root.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        panels = study_sources(args, Path(tmp))
    stats = {}
    for name, panel in panels.items():
        left, right = panel["bounds"]
        run(root / "native" / name, ["--input", root / "panels" / name / "region.tsv",
                                     "--region", f"1:{left}-{right}", "--lead", panel["lead"]])
        stats[name] = check_points(root, name, panel)
    require(sum(x["allele_records"] for x in stats.values()) == 8052, "Unexpected study row count")
    result = {"panels": stats, "population_ld": "not supplied", "tracks": "not requested"}
    if args.tracks:
        if not all(p.is_file() for p in args.tracks):
            raise Unavailable("Supply both UCSC hg19 slices or omit --tracks.")
        genes, rates = tracks.load_pair(*args.tracks)
        require((genes["genome"], genes["chrom"], int(genes["start"]), int(genes["end"]))
                == ("hg19", "chr1", 21750000, 22000000), "Use the specified ALPL track interval.")
        inputs = root / "annotations"
        tracks.prepare(genes, rates, inputs)
        run(root / "alpl", ["--input", root / "panels/R040-ALP/region.tsv", "--region", "1:21750001-22000000",
                            "--lead", panels["R040-ALP"]["lead"], "--genes", inputs / "genes.tsv",
                            "--recombination", inputs / "rates.tsv",
                            "--title", "UK Biobank alkaline phosphatase interaction near ALPL"])
        result["tracks"] = tracks.compare(genes, rates, root / "alpl")

    # Separate constructed controls keep the published ranges unmodified.
    def tiny(name, p):
        path = root / (name + ".tsv")
        path.write_text(f"variant\tchromosome\tposition\tp\na\t1\t1\t0.5\nb\t1\t2\t{p}\n", encoding="utf-8")
        return ["--input", path, "--region", "1:1-3"]

    run(root / "missing-p", tiny("missing-p", "NA"), warning="missing P value")
    require([r["variant"] for r in rows(root / "missing-p/points.tsv")] == ["a"], "Missing P was plotted")
    run(root / "invalid-p", tiny("invalid-p", "1.1"), 2, "FAIL2")
    run(root / "missing-file", ["--input", root / "absent.tsv", "--region", "1:1-3"], 3, "SKIP3")
    result["controls"] = {"missing_p": "warned and omitted", "invalid_p": 2, "absent_file": 3}
    (root / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"PASS. Checked 8,052 allele records and all three leads. See {root / 'summary.json'}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--sources", type=Path, help="directory of the three pinned byte ranges")
    group.add_argument("--download", action="store_true", help="read the three public file prefixes")
    parser.add_argument("--tracks", type=Path, nargs=2, metavar=("GENES_JSON", "RATES_JSON"))
    args = parser.parse_args()
    if not args.jar.is_file() or not shutil.which("java"):
        raise Unavailable("Supply the full CLI JAR and put Java on PATH.")
    require(__debug__, "Run without Python optimization so the upstream comparison checks are enabled.")
    require(not args.out.exists(), "Use a fresh --out directory.")
    verify(args)


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print(f"SKIP3. {exc} Restore prerequisites and retry in a fresh directory.", file=sys.stderr)
        sys.exit(3)
    except (AssertionError, ValueError, OSError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc} Check inputs and retry in a fresh directory.", file=sys.stderr)
        sys.exit(2)
