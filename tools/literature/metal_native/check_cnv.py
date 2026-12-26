"""Check public P114 aggregate rows and independent synthetic METAL controls.

Supply gene_assoc_EAS_final.txt and gene_assoc_META.txt from Zenodo 19057959.
Also supply the article's 41588_2026_2732_MOESM4_ESM.xlsx for the matched ST14 subset.
The full EUR input and original permutations are unavailable in that deposit.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
from statistics import NormalDist, quantiles
import subprocess

PINS = {
    "EAS": "8c5735d8c9d0aad82e2bcb8c19b3ecec5ab6e59b301850d648f646b284152615",
    "META": "a285dc4991a9b482c064361673384413a3aad65782bc0b5348a9334bad45a792",
}
CUTOFF = 3.17e-5
NORMAL = NormalDist()
TOL = 5e-11


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pin(label, path):
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    require(digest == PINS[label], f"Restore the original {label} file from Zenodo 19057959")


def table(path, header, keys="GENE CNV_type"):
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        require(rows.fieldnames == header.split(), f"Unexpected columns in {path.name}")
        for row in rows:
            require(None not in row and None not in row.values(), f"Ragged row in {path.name}")
            key = tuple(row[field] for field in keys.split())
            require(key not in result, f"Duplicate {key} in {path.name}")
            result[key] = row
    return result


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run(args, mode, folder, *options):
    directory = args.out / folder
    subprocess.run([args.java, "-jar", args.jar, "metal-native", "--cnv", mode, *options,
                    "--out", directory, "--no-log", "--no-config"],
                   check=True, timeout=180, cwd=args.out)
    status = json.loads((directory / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0, f"{mode} did not complete")
    return directory


def score(beta, p):
    # SAMPLESIZE uses the two-sided P and sign of the effect.
    return math.copysign(-NORMAL.inv_cdf(p / 2), beta)


def compare(errors, key, row, field, expected):
    actual = float(row[field])
    absolute = 0 if field in ("P", "threshold") else TOL
    require(math.isclose(actual, expected, rel_tol=TOL, abs_tol=absolute),
            f"{key} {field} returned {actual}, expected {expected}")
    errors[field] = max(errors.get(field, 0.0), abs(actual - expected))


def audit(args):
    pin("EAS", args.eas)
    pin("META", args.meta)
    eas = table(args.eas, "EAS_GENE EAS_P EAS_BETA EAS_SE EAS_CNV_type start end seqname gene_name",
                "EAS_GENE EAS_CNV_type")
    meta = table(args.meta, "META_GENE META_P META_Zscore META_CNV_type start end seqname gene_name",
                 "META_GENE META_CNV_type")
    require(len(eas) == 2183 and len(meta) == 3413 and eas.keys() <= meta.keys(), "Invalid event union")
    counts = {}
    for label, data, unique, deletions in [("EAS", eas, 1930, 1121), ("META", meta, 2857, 1506)]:
        events = Counter(kind for _, kind in data)
        require(events == {"del": deletions, "dup": len(data) - deletions}, f"{label} event counts")
        require(len({gene for gene, _ in data}) == unique, f"{label} gene count")
        counts[label] = dict(rows=len(data), unique_genes=unique, both_types=len(data) - unique,
                             events=dict(events))
    folder = run(args, "audit", "audit", "--eas", args.eas, "--meta", args.meta)
    rows = table(folder / "audit.tsv",
                 "GENE CNV_type gene_name EAS_P EAS_Z META_P META_Zscore below_cutoff coverage")
    require(rows.keys() == meta.keys(), "Incomplete audit keys")
    errors, hits = {}, Counter()
    for key, published in meta.items():
        row = rows[key]
        require(row["gene_name"] == published["gene_name"], f"{key} gene label")
        for field in ("META_P", "META_Zscore"):
            require(float(row[field]) == float(published[field]), f"{key} changed {field}")
        below = float(published["META_P"]) < CUTOFF
        require(row["below_cutoff"] == str(below).lower(), f"{key} META cutoff")
        if below:
            hits[key[1]] += 1
        if key in eas:
            source = eas[key]
            require(all(source[k] == published[k] for k in ("start", "end", "seqname", "gene_name")),
                    f"{key} inconsistent annotation")
            require(row["coverage"] == "EAS_AND_META" and float(row["EAS_P"]) == float(source["EAS_P"]),
                    f"{key} EAS coverage")
            compare(errors, key, row, "EAS_Z", score(float(source["EAS_BETA"]), float(source["EAS_P"])))
        else:
            require(row["coverage"] == "META_ONLY" and row["EAS_P"] == row["EAS_Z"] == "NA",
                    f"{key} unsupported EAS values")
    require(sum(hits.values()) == 155, "Unexpected number below the published cutoff")
    pin("EAS", args.eas)
    pin("META", args.meta)
    return dict(source="https://doi.org/10.5281/zenodo.19057959", sha256=PINS, counts=counts,
                meta_only=len(meta) - len(eas), checked_signed_scores=len(eas),
                below_cutoff=sum(hits.values()), below_cutoff_by_type=dict(hits),
                maximum_absolute_errors=errors)


def synthetic_key(i):
    return f"ENSG{i // 2 + 1:011d}", ("del", "dup")[i % 2]


def pool(args):
    # Vary SE independently of P. Include cancellation, singletons, a null score,
    # strong signals and a nonzero Q below the METAL heterogeneity tolerance.
    cases = [
        ((-0.2, 0.3, 0.05, 1200), (0.2, 0.3, 0.05, 1200)),
        ((0.4, 0.2, 0.25, 2600), (0.8, 0.2, 0.25, 2600)),
        ((0.0, 1.0, 1.0, 100), (-0.1, 1.1, 0.2, 200)),
        ((0.5, 0.9, 1e-60, 1200), (0.2, 1.5, 1e-25, 1400)),
        ((-1.1, 0.5, 3.16e-5, 450), None),
        (None, (0.7, 1.2, 3.18e-5, 570)),
        ((0.3, 0.7, 0.2, 800), (0.6, 0.9, 0.200001, 800)),
    ]
    rng = random.Random(114)
    for i in range(len(cases), 128):
        pair = []
        for side in range(2):
            if i % 9 == side:
                pair.append(None)
            else:
                sign = -1 if (i >> side) & 1 else 1
                pair.append((sign * (0.05 + rng.random()), 0.01 + rng.random(),
                             10 ** (-9 * rng.random()), 100 + int(rng.random() * 40000)))
        cases.append(tuple(pair))
    inputs = {synthetic_key(i): pair for i, pair in enumerate(cases)}
    files = [args.out / "synthetic-eas.tsv", args.out / "synthetic-eur.tsv"]
    for side, path in enumerate(files):
        keys = reversed(inputs) if side else iter(inputs)
        write(path, "GENE CNV_type BETA SE P N", ((*k, *inputs[k][side]) for k in keys
                                                 if inputs[k][side] is not None))
    folder = run(args, "p114", "pool", "--eas", files[0], "--eur", files[1])
    rows = table(folder / "genes.tsv", "GENE CNV_type N Z P log10P Direction Q df I2 log10HetP below_cutoff")
    require(rows.keys() == inputs.keys(), "Synthetic union differs")
    errors, coverage = {}, Counter()
    hits = 0
    for key, pair in inputs.items():
        row = rows[key]
        present = [(score(b, p), n) for b, _, p, n in filter(None, pair)]
        direction = "".join("?" if not r else "0" if r[2] == 1 else "+" if r[0] > 0 else "-" for r in pair)
        require(row["Direction"] == direction, f"{key} direction")
        coverage["both" if len(present) == 2 else "eas_only" if pair[0] else "eur_only"] += 1
        n = sum(size for _, size in present)
        z = math.fsum(value * math.sqrt(size) for value, size in present) / math.sqrt(n)
        p = math.erfc(abs(z) / math.sqrt(2))
        df = len(present) - 1
        # Squared component perpendicular to the square-root weight vector.
        q = 0.0
        if df:
            (a, na), (b, nb) = present
            q = (a * math.sqrt(nb) - b * math.sqrt(na)) ** 2 / n
        i2 = 100 * (1 - df / q) if q > df else 0.0
        het = math.erfc(math.sqrt(q / 2)) if df and q >= 1e-7 else 1.0
        require(float(row["N"]) == n and int(row["df"]) == df, f"{key} weight or df")
        for name, expected in (("Z", z), ("P", p), ("log10P", math.log10(p)), ("Q", q),
                               ("I2", i2), ("log10HetP", math.log10(het))):
            compare(errors, key, row, name, expected)
        require(row["below_cutoff"] == str(p < CUTOFF).lower(), f"{key} pooled cutoff")
        hits += p < CUTOFF
    return dict(rows=len(rows), coverage=dict(coverage), below_cutoff=hits, maximum_absolute_errors=errors)


def permutations(args):
    rng = random.Random(11403)
    groups, tests = 100, 128
    panels = [[rng.random() for _ in range(tests)] for _ in range(groups)]
    path = args.out / "synthetic-permutations.tsv"
    write(path, "PERM GENE CNV_type P",
          ((i + 1, *synthetic_key(j), values[j]) for i, values in enumerate(panels)
           for j in (range(tests) if i % 2 else reversed(range(tests)))))
    folder = run(args, "permutations", "permutations", "--permutations", path)
    rows = table(folder / "thresholds.tsv", "method permutations tests threshold", "method")
    pooled = sorted(value for values in panels for value in values)
    subsets = {"MIN_PER_PERMUTATION": [min(values) for values in panels],
               "POOLED_LOWEST_FIVE_PERCENT": pooled[:len(pooled) // 20]}
    require(rows.keys() == {(k,) for k in subsets}, "Unexpected cutoff methods")
    expected, errors = {}, {}
    for key, sample in subsets.items():
        threshold = quantiles(sample, n=20, method="inclusive")[0]
        row = rows[key,]
        require(int(row["permutations"]) == groups and int(row["tests"]) == tests, f"{key} dimensions")
        compare(errors, key, row, "threshold", threshold)
        expected[key] = threshold
    require(len(set(expected.values())) == 2, "Controls must distinguish the two quantiles")
    return dict(permutations=groups, tests_per_permutation=tests, rows=len(pooled),
                thresholds=expected, maximum_absolute_errors=errors)


def supplementary(args):
    import re
    import xml.etree.ElementTree as ET
    import zipfile

    with args.workbook.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    require(digest == "01b41be3a949dd56548907c04e604fa8029c7e83743aac1979fe1696fff6cdaa",
            "Restore the published P114 supplementary tables")
    with zipfile.ZipFile(args.workbook) as book:
        names = [s.get("name") for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        require(names[14:16] == ["ST14", "ST15"], "Unexpected sheet order")
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def sheet(i):
            xml = ET.fromstring(book.read(f"xl/worksheets/sheet{i+1}.xml"))
            rows = []
            for row in xml.findall(".//{*}row"):
                entry = {}
                for item in row.findall("{*}c"):
                    text = item.findtext("{*}v")
                    if text:
                        entry[item.get("r").rstrip("0123456789")] = strings[int(text)] if item.get("t") == "s" else text
                if entry:
                    rows.append(entry)
            return rows

        st14, st15 = sheet(14), sheet(15)
    require(st14[1]["C"] == "Gene" and st14[1]["K"] == "EUR_P" and st15[1]["D"] == "META_P",
            "Unexpected supplementary table columns")
    kind = {"Deletion": "del", "Duplication": "dup"}
    records = table(args.out / "audit/audit.tsv",
                    "GENE CNV_type gene_name EAS_P EAS_Z META_P META_Zscore below_cutoff coverage")
    eas = table(args.eas, "EAS_GENE EAS_P EAS_BETA EAS_SE EAS_CNV_type start end seqname gene_name",
                "EAS_GENE EAS_CNV_type")
    hits = set()
    for r in st15[2:]:
        if "A" not in r:
            continue
        key = r["A"], kind[r["F"]]
        require(key not in hits, f"Duplicate ST15 key {key}")
        hits.add(key)
        require(float(r["D"]) == float(records[key]["META_P"])
                and float(r["E"]) == float(records[key]["META_Zscore"]), f"ST15 mismatch {key}")
    require(hits == {k for k, row in records.items() if row["below_cutoff"] == "true"}, "ST15 set differs")

    candidates, excluded = {}, []
    for r in st14[2:]:
        key = r["C"], kind[r["B"]]
        require(key not in candidates, f"Repeated ST14 key {key}")
        candidates[key] = r
        if key not in eas or key not in records:
            reason = "UNMATCHED" if re.fullmatch(r"ENSG[0-9]{11}", key[0]) else "INVALID_ID"
            excluded.append((*key, reason))
    include = [k for k in candidates if k in eas and k in records]
    require(len(candidates) == 236 and len(include) == 212, "Unexpected ST14 overlap")
    write(args.out / "excluded.tsv", "GENE CNV_type reason", excluded)
    fields = "GENE CNV_type BETA SE P N"
    east = args.out / "measured-eas.tsv"
    write(east, fields, ((*k, eas[k]["EAS_BETA"], eas[k]["EAS_SE"], eas[k]["EAS_P"], 44161)
                         for k in include))
    # Use the full EAS export consistently. The archived *permutation* input
    # count is a sensitivity analysis, not evidence of the primary EUR weights.
    comparisons = {}
    for count in (34257, 34256):
        europe = args.out / f"measured-eur-{count}.tsv"
        write(europe, fields, ((*k, candidates[k]["I"], candidates[k]["J"], candidates[k]["K"], count)
                               for k in include))
        output = run(args, "p114", f"measured-{count}", "--eas", east, "--eur", europe)
        results = table(output / "genes.tsv", "GENE CNV_type N Z P log10P Direction Q df I2 log10HetP below_cutoff")
        require(set(results) == set(include), "ST14 pooled keys changed")
        errors, rows = {}, []
        for k in include:
            r = candidates[k]
            a = eas[k]
            za = score(float(a["EAS_BETA"]), float(a["EAS_P"]))
            zb = score(float(r["I"]), float(r["K"]))
            z = (math.sqrt(44161) * za + math.sqrt(count) * zb) / math.sqrt(44161 + count)
            p = math.erfc(abs(z) / math.sqrt(2))
            compare(errors, k, results[k], "Z", z)
            compare(errors, k, results[k], "P", p)
            require(int(results[k]["N"]) == 44161 + count and int(results[k]["df"]) == 1, f"Bad coverage {k}")
            observed = records[k]
            difference = abs(float(results[k]["Z"]) - float(observed["META_Zscore"]))
            rows.append((*k, observed["gene_name"], a["EAS_P"], r["H"], r["K"], results[k]["Z"],
                         observed["META_Zscore"], difference, results[k]["P"], observed["META_P"],
                         results[k]["below_cutoff"] == observed["below_cutoff"]))
        rows.sort(key=lambda x: -x[8])
        write(args.out / f"comparison-{count}.tsv",
              "GENE CNV_type symbol EAS_P ST14_EAS_P ST14_EUR_P calculated_Z published_Z abs_delta_Z "
              "calculated_P published_P same_cutoff_call", rows)
        comparisons[str(count)] = dict(rows=len(rows), maximum_absolute_errors=errors,
                                       max_abs_delta_published_z=rows[0][8],
                                       within_half_last_z_digit=sum(r[8] <= .0005 for r in rows),
                                       abs_delta_z_above_01=sum(r[8] > .1 for r in rows),
                                       matching_cutoff_calls=sum(r[-1] for r in rows),
                                       called_below_cutoff=sum(float(r[9]) < CUTOFF for r in rows))
    printed_eas, printed_eur = args.out / "st14-eas.tsv", args.out / "st14-eur.tsv"
    paired = [k for k in include if float(candidates[k]["F"]) != 0]
    require(len(paired) == 211, "Unexpected number of unambiguous ST14 directions")
    write(printed_eas, fields, ((*k, candidates[k]["F"], candidates[k]["G"], candidates[k]["H"], 44161)
                               for k in paired))
    write(printed_eur, fields, ((*k, candidates[k]["I"], candidates[k]["J"], candidates[k]["K"], 34257)
                               for k in paired))
    joint = run(args, "p114", "st14", "--eas", printed_eas, "--eur", printed_eur)
    direct = table(joint / "genes.tsv", "GENE CNV_type N Z P log10P Direction Q df I2 log10HetP below_cutoff")
    require(set(direct) == set(paired), "ST14-only pooled keys changed")
    errors, rows = {}, []
    for k in include:
        r = candidates[k]
        if k not in direct:
            rows.append((*k, records[k]["gene_name"], "ZERO_EAS_BETA", "NA", records[k]["META_Zscore"], "NA", "NA"))
            continue
        z = (math.sqrt(44161)*score(float(r["F"]), float(r["H"]))
             + math.sqrt(34257)*score(float(r["I"]), float(r["K"]))) / math.sqrt(78418)
        compare(errors, k, direct[k], "Z", z)
        compare(errors, k, direct[k], "P", math.erfc(abs(z) / math.sqrt(2)))
        delta = abs(float(direct[k]["Z"]) - float(records[k]["META_Zscore"]))
        rows.append((*k, records[k]["gene_name"], "COMPARED", direct[k]["Z"], records[k]["META_Zscore"],
                     delta, direct[k]["below_cutoff"] == records[k]["below_cutoff"]))
    write(args.out / "comparison-st14.tsv",
          "GENE CNV_type symbol status calculated_Z published_Z abs_delta_Z same_cutoff_call", rows)
    ok = [r for r in rows if r[3] == "COMPARED"]
    st14_only = dict(rows=len(ok), excluded_zero_beta=len(rows)-len(ok), maximum_absolute_errors=errors,
                     max_abs_delta_published_z=max(r[6] for r in ok), matching_cutoff_calls=sum(r[7] for r in ok),
                     within_half_last_z_digit=sum(r[6] <= .0005 for r in ok))
    return dict(st14_only=st14_only, workbook_sha256=digest, st15_exact_rows=len(hits), st14_rows=len(candidates),
                exclusions=dict(Counter(x[2] for x in excluded)), compared_by_eur_n=comparisons,
                scope="EAS export plus ST14 EUR estimates at stated cohort sizes. Residual differences retained. "
                      "The primary historical weights are unavailable.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "eas", "meta", "workbook", "out"):
        parser.add_argument("--" + name, type=lambda arg: Path(arg).resolve(), required=True)
    args = parser.parse_args()
    try:
        args.java = Path(shutil.which(args.java) or args.java).resolve(strict=True)
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        args.out.mkdir(parents=True, exist_ok=False)
        report = dict(scope="Public EAS and META audit, partial ST14 pooling, ST15 check and synthetic controls.",
                      cutoff=CUTOFF, tolerance=TOL, audit=audit(args), pool=pool(args),
                      permutations=permutations(args), supplementary=supplementary(args))
        with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as handle:
            json.dump(report, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
    except (FileNotFoundError, PermissionError, subprocess.CalledProcessError) as exc:
        if isinstance(exc, subprocess.CalledProcessError) and exc.returncode != 3:
            parser.exit(2, f"FAIL2. {exc}. Review Java diagnostics and retry with a fresh --out.\n")
        parser.exit(3, f"SKIP3. {exc}. Restore inputs, JAR and Java access, then retry with a fresh --out.\n")
    except (ValueError, ArithmeticError, KeyError, OSError, csv.Error, subprocess.TimeoutExpired) as exc:
        parser.exit(2, f"FAIL2. {exc}. Check input and output formats, then retry with a fresh --out.\n")
    print("PASS. Checked 3,413 published events, 212 paired ST14 inputs, ST15 and both synthetic controls.")
    print("WARNING. Complete original European inputs and permutation panels are missing from the deposit.")


if __name__ == "__main__":
    main()
