#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check single-causal Java ABF batches on the seven public R034 intervals."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

from verify import H, KEY, TOLERANCE, check, indexed, same_ids, sha256, table

TOOLS = Path(__file__).resolve().parents[3] / "tools" / "literature"
PREPARE = TOOLS / "hyprcoloc_study_prepare.py"
REGIONS = {"GCKR", "ABCG8", "ABCB11", "ABCB1", "CYP7A1", "SERPINA1", "HNF4A"}


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def prepare(source, root):
    raw = root / "regions"
    if source.is_file():
        raw.mkdir()
        with zipfile.ZipFile(source) as archive:
            for name in ["ranges.json"] + [g + suffix for g in REGIONS for suffix in
                                           ("-nmr.tsv.gz", "-icp.tsv.gz")]:
                (raw / name).write_bytes(archive.read(name))
    else:
        raw = source
    ranges = json.loads((raw / "ranges.json").read_text(encoding="utf-8"))
    check(set(ranges) == REGIONS, "Expected all seven R034 intervals")
    for gene, spec in ranges.items():
        for kind in ("nmr", "icp"):
            record = spec[kind]
            check(record["build"] == "GRCh38" and record["region"] == spec["nmr"]["region"],
                  f"{gene}: inconsistent region or build")
            check(sha256(raw / f"{gene}-{kind}.tsv.gz") == record["sha256"],
                  f"{gene}: {kind} input changed")
    aligned = root / "aligned"
    subprocess.run([sys.executable, "-B", PREPARE, raw, aligned], cwd=root, check=True)
    audit = json.loads((aligned / "harmonization.json").read_text(encoding="utf-8"))
    traits, pairs, inputs = [], [], {}
    for gene, spec in sorted(ranges.items()):
        name = spec["trait"]
        beta = indexed(aligned / gene / "betas.tsv", ("variant",), (name, "ICP"))
        se = indexed(aligned / gene / "ses.tsv", ("variant",), (name, "ICP"))
        same_ids(beta, se, gene)
        check(len(beta) == audit[gene]["matched"] >= 2, f"{gene}: variant count")
        inputs[gene] = dict(accession=spec["accession"], metabolite=name,
                            grch38=spec["nmr"]["region"], hg19_bounds=spec["hg19_bounds"],
                            nmr=spec["nmr"]["url"], icp=spec["icp"]["url"],
                            matched=len(beta), flipped=audit[gene]["flipped"], stats_sha256={})
        # Study-wide N is descriptive here. Beta/variance fits use known sdY or the cc prior.
        for suffix, label, metadata in [
                ("nmr", name, ("quant", 136016, 1, "NA")),
                ("icp", "ICP", ("cc", 173746, "NA", 1460 / 173746))]:
            trait = gene + "-" + suffix
            stats = root / (trait + ".tsv")
            write(stats, ("SNP", "beta", "varbeta"),
                  ((key[0], row[label], float(se[key][label]) ** 2) for key, row in beta.items()))
            traits.append((trait, *metadata, stats.name, "NA"))
            inputs[gene]["stats_sha256"][suffix] = sha256(stats)
        pairs.append((gene, "regions", gene + "-nmr", gene + "-icp"))
    write(root / "traits.tsv", ("trait", "type", "n", "sdY", "s", "stats", "ld"), traits)
    write(root / "pairs.tsv", ("comparison", "group", "trait1", "trait2"), pairs)
    return inputs


def compare(root, inputs):
    result = {}
    for filename, key, exact, numeric in [
            ("signals.tsv", KEY, ("group", "nsnps", "decision"), H),
            ("maxima.tsv", KEY, ("group", "nsnps", "decision"), H),
            ("snps.tsv", (*KEY, "SNP"), ("group", "rank", "in_set"), ("posterior", "cumulative"))]:
        left, right = [indexed(root / engine / filename, key, (*exact, *numeric))
                       for engine in ("r", "native")]
        same_ids(left, right, filename)
        check(list(left) == list(right), f"{filename}: row order")
        if filename == "signals.tsv":
            check({k[0] for k in left} == REGIONS and len(left) == len(REGIONS), "Missing region")
            for k, row in left.items():
                check(int(row["nsnps"]) == inputs[k[0]]["matched"], f"{k}: SNP count")
            result["decisions"] = {k[0]: row["decision"] for k, row in left.items()}
        elif filename == "snps.tsv":
            check(len(left) == sum(d["matched"] for d in inputs.values()), "SNP count mismatch")
            result["in_set"] = sum(row["in_set"] == "true" for row in left.values())
        else:
            result["maxima"] = [k[0] for k in left]
        errors = dict.fromkeys(numeric, 0.)
        for k, row in left.items():
            for field in exact:
                check(row[field] == right[k][field], f"{filename} {k}: different {field}")
            for field in numeric:
                err = abs(float(row[field]) - float(right[k][field]))
                check(math.isfinite(err) and err <= TOLERANCE, f"{filename} {k} {field}: error {err}")
                errors[field] = max(errors[field], err)
        result[filename] = dict(rows=len(left), maximum_absolute_error=errors)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "regions", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    check(not args.out.exists() and args.out.parent.is_dir(), "Choose a new file in an existing directory")
    java, jar, rscript, source = [p.resolve(strict=True) for p in
                                  (args.java, args.jar, args.rscript, args.regions)]
    settings = ["--p1", "1e-5", "--p2", "1e-5", "--p12", "1e-6", "--h4", "0.8", "--odds", "5"]
    report = dict(jar_sha256=sha256(jar), preparation_sha256=sha256(PREPARE), settings=settings)
    with tempfile.TemporaryDirectory(prefix="coloc-regions-") as tmp:
        root = Path(tmp).resolve()
        report["inputs"] = prepare(source, root)
        for engine in ("r", "native"):
            command = [java, "-jar", jar, "coloc-signals", "--method", "abf", "--engine", engine,
                       "--traits", root / "traits.tsv", "--pairs", root / "pairs.tsv",
                       "--out", root / engine, *settings]
            if engine == "r":
                command.extend(["--rscript", rscript])
            try:
                subprocess.run(command, cwd=root, check=True)
            except subprocess.CalledProcessError:
                for name in ("WARNINGS.md", "comparisons.tsv", "R.log"):
                    path = root / engine / name
                    if path.is_file():
                        print(path.read_text(encoding="utf-8", errors="replace")[-1500:], file=sys.stderr)
                raise
            statuses = indexed(root / engine / "comparisons.tsv", ("comparison",), ("status",))
            check({k[0] for k in statuses} == REGIONS and all(v["status"] == "OK" for v in statuses.values()),
                  f"{engine}: incomplete fits")
        runtime, = table(root / "r" / "runtime.tsv", ("R", "coloc", "susieR"))
        native, = table(root / "native" / "runtime.tsv", ("engine", "method"))
        check(runtime["coloc"] in ("5.2.3", "6.0.3") and runtime["susieR"] == "0.14.2",
              f"Unexpected R runtime {runtime}")
        check(native["engine"] == "native" and native["method"] == "abf", "Unexpected native runtime")
        report.update(runtime=runtime, comparison=compare(root, report["inputs"]))
    check(sha256(jar) == report["jar_sha256"] and sha256(PREPARE) == report["preparation_sha256"],
          "Inputs changed during the check")
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
