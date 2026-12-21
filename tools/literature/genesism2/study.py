# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract the R051 UKB GENESIS M2 benchmarks and compare optional height fits."""
import argparse
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile


DOI = "10.1016/j.ajhg.2025.04.004"
XML, XLSX = "PMC12256796.1.xml", "mmc2.xlsx"
SHA = {XML: "5968498f6482b60002fcaa7fd65a4b2ccca894eb091afde15841ad88cd0529b0",
       XLSX: "75e71a8148cad8f4c12a68a9a07af6ccc420a0afe1dff92c67dee75baf2f0ad5"}
M = {"autosome": 1070777, "X": 38231}
PARAMS = ("pi", "pi_se", "sigma2", "sigma2_se", "h2", "h2_se")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def pinned(refs, name):
    payload = (refs / name).read_bytes()
    check(sha256(payload).hexdigest() == SHA[name], f"Restore the original R051 file {name}")
    return payload


def tables(raw):
    """Read only the four small sheets. Retain cell addresses across merged or blank cells."""
    with ZipFile(BytesIO(raw)) as book:
        def xml(part):
            return ET.fromstring(book.read("xl/" + part + ".xml"))

        sheets = xml("workbook").findall(".//{*}sheet")
        check([s.get("name") for s in sheets[:4]] == ["Table S2", "Table S3", "Table S4", "Table S5"],
              "Check the R051 workbook sheet order")
        strings = ["".join(s.itertext()) for s in xml("sharedStrings").findall("{*}si")]
        result = []
        for i in range(1, 5):
            rows = {}
            for row in xml(f"worksheets/sheet{i}").findall(".//{*}row"):
                cells = {}
                for c in row.findall("{*}c"):
                    key = re.match("[A-Z]+", c.attrib["r"]).group()
                    value = c.findtext("{*}v", "")
                    cells[key] = strings[int(value)] if c.get("t") == "s" else value
                if any(cells.values()):
                    rows[int(row.attrib["r"])] = cells
            result.append(rows)
        return result


def keyed(rows, key, cohort):
    ukb = [row for row in rows.values() if row.get(cohort) == "UKB"]
    result = {row[key]: row for row in ukb}
    check(len(result) == len(ukb) == 48 and "height" in result, "Expected 48 distinct UKB traits")
    return result


def extract(refs):
    doc = ET.fromstring(pinned(refs, XML))
    check(any(n.get("pub-id-type") == "doi" and n.text == DOI for n in doc.iter("article-id")),
          "Check the R051 article DOI")
    methods = [" ".join("".join(p.itertext()).split()) for p in doc.iter("p")]
    check(any("M2 in GENESIS" in p and all(f"{m:,}" in p for m in M.values()) for p in methods),
          "Check the M2 reference SNP counts in the article")
    check(any("439 in PAR and 37,792 in non-PAR" in p for p in methods), "Check the chrX panel")
    s2, s3, s4, s5 = tables(pinned(refs, XLSX))
    sizes = keyed(s2, "B", "D")
    h2 = keyed(s3, "A", "B")
    check(sizes.keys() == h2.keys(), "Tables S2 and S3 have different UKB traits")
    check(s2[4]["J"] == s2[4]["O"] == "N", "Check Table S2 sample sizes")
    for col in ("E", "O", "AA"):
        check(s3[4][col] == "GENESIS", f"Check Table S3 GENESIS column {col}")
    records = []
    for sex, table, sheet, count_col, s3_auto, s3_x in (
            ("female", "S4", s4, "J", "IJ", "EF"), ("male", "S5", s5, "O", "ST", "OP")):
        seen = set()
        for idx, raw in sheet.items():
            if idx < 4:
                continue
            trait = raw["A"]
            check(trait in sizes and trait not in seen, f"Check {table} trait at row {idx}")
            seen.add(trait)
            n = int(sizes[trait][count_col])
            check(n > 0, f"Check Table S2 sample count for {trait}")
            for region, columns, verify in (("autosome", "BCFGJKNO", s3_auto), ("X", "DEHILMPQ", s3_x)):
                label = f"{table} {trait} {region}"
                suffix = "autosomes" if region == "autosome" else "x"
                names = ("pic", "pic.se", "sigmasq", "sigmasq.se", "h2", "h2.se", "nbr.sSNP", "nbr.sSNP.se")
                check(all(sheet[3][col] == f"{name}.{suffix}" for col, name in zip(columns, names, strict=True)),
                      f"Check column headers in {label}")
                values = [float(raw[k]) for k in columns]
                check(all(math.isfinite(v) and v >= 0 for v in values), f"Check estimates in {label}")
                r = dict(trait=trait, sex=sex, region=region, M=M[region], n_s2=n)
                r.update(zip((*PARAMS, "n_causal", "n_causal_se"), values, strict=True))
                product = M[region] * r["pi"] * r["sigma2"]
                check(float(format(product, ".3g")) == r["h2"], f"Check rounded M × pi × sigma2 in {label}")
                for name, column in zip(("h2", "h2_se"), verify, strict=True):
                    check(math.isclose(r[name], float(h2[trait][column])/100, rel_tol=1e-12, abs_tol=0),
                          f"Check {name} against Table S3 in {label}")
                for target, coefficient in (("n_causal", "pi"), ("n_causal_se", "pi_se")):
                    check(abs(r[target] - M[region]*r[coefficient]) <= 0.5, f"Check {target} in {label}")
                records.append(dict(r, h2_product=product, source=table, source_row=idx))
        check(seen == sizes.keys(), f"Missing UKB trait in {table}")

    # S3 averages the separately reported h² values, not fitted effect-size parameters.
    for trait, r in h2.items():
        for f, m, avg in (("EF", "OP", "AA AB"), ("IJ", "ST", "AE AF")):
            h, se = avg.split()
            expected = (float(r[f[0]]) + float(r[m[0]]))/2
            expected_se = math.hypot(float(r[f[1]]), float(r[m[1]]))/2
            check(abs(expected-float(r[h])) <= 2e-8 and abs(expected_se-float(r[se])) <= 5e-9,
                  f"Check sex-combined estimates in Table S3 for {trait}")
    return records


def read_fit(path, region):
    data = path.read_bytes()
    reader = csv.DictReader(StringIO(data.decode("utf-8-sig")), delimiter="\t")
    header = reader.fieldnames or []
    check(len(set(header)) == len(header) and set((*PARAMS, "M")) <= set(header), f"Check columns in {path}")
    rows = list(reader)
    check(len(rows) == 1 and None not in rows[0] and None not in rows[0].values(), f"Expected one row in {path}")
    check(float(rows[0]["M"]) == M[region], f"Wrong M for {path}")
    fitted = {k: float(rows[0][k]) for k in PARAMS}
    check(all(math.isfinite(x) and x >= 0 for x in fitted.values()) and fitted["pi"] <= 1,
          f"Check fitted estimates and standard errors in {path}")
    return fitted, sha256(data).hexdigest()


def compare(records, fits):
    differences, sources = [], {}
    for r in records:
        if r["trait"] != "height":
            continue
        name = r["sex"] + "-" + r["region"]
        directory = fits / name
        if not directory.exists():
            continue
        estimates, sources[name] = read_fit(directory / "estimates.tsv", r["region"])
        for parameter, value in estimates.items():
            target = r[parameter]
            differences.append(dict(fit=name, trait="height", parameter=parameter, published=target,
                                    fitted=value, difference=value-target))
    check(sources, "Supply at least one height fit under {female,male}-{X,autosome}/estimates.tsv")
    return differences, sources


def tsv(path, data):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fits", type=Path, help="Parent of the available UKB height fit directories")
    args = parser.parse_args()
    try:
        records = extract(args.refs)
        differences, sources = compare(records, args.fits) if args.fits else ([], {})
        report = dict(
            status="PASS", scope="Published UKB tables and M2 arithmetic only", doi=DOI, sha256=SHA,
            traits=48, sex_specific_estimates=len(records), sex_combined_pairs_checked=96, M=M,
            height=[r for r in records if r["trait"] == "height"],
            comparison=dict(fit_sha256=sources, rows=len(differences), difference="fitted minus published",
                            interpretation="Descriptive height differences only. No fit equivalence test."),
            warnings=[
                "Table S2 gives sex-specific trait totals. The authors used intersections of inclusion lists "
                "with separate UKB sample files for autosomes, X non-PAR and PAR. Treat runs using n_s2 as "
                "sensitivity analyses. Supply the correct region-specific counts for an exact rerun.",
                "Table S3 uses percentages. Tables S4 and S5 report fractions. All published h2 values in "
                "these latter tables match M × pi × sigma2 at three significant digits. The product calculated "
                "from the reported parameters is retained separately. Published SEs come directly from the tables.",
                "The captions of Tables S4 and S5 refer back to Table S2 for h2. Table S3 contains those estimates.",
                "Use the authors' extended X reference files. UKB height fits must be assigned to the correct "
                "sex and region directories. File placement alone cannot verify the input population."
            ])
        args.out.mkdir()
        tsv(args.out / "published.tsv", records)
        if differences:
            tsv(args.out / "comparison.tsv", differences)
        with (args.out / "study.json").open("x", encoding="utf8") as f:
            json.dump(report, f, indent=2, allow_nan=False, ensure_ascii=False)
            f.write("\n")
        print(f"Checked {len(records)} published estimates and compared {len(sources)} height fits.")
        print("WARNING. Review the region-specific sample counts and rounding caveats in study.json.", file=sys.stderr)
    except (ValueError, OSError, KeyError, csv.Error, ET.ParseError, BadZipFile) as ex:
        parser.exit(2, f"FAIL2. {ex}\nRestore the pinned files, check fit paths and use a new output directory.\n")


if __name__ == "__main__":
    main()
