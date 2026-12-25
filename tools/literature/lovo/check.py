# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native leave-one-variant-out models with base R. Supply a local R009 supplement for the public audit."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

WORKBOOK = "87006b41762ad6c8ede3902bd0adf1c6ab44f00997f8435d6c65c6d26fb6e113"


def read_stx4(path):
    import xml.etree.ElementTree as et
    import zipfile
    with zipfile.ZipFile(path) as z:
        sheets = et.fromstring(z.read('xl/workbook.xml')).find('{*}sheets')
        if sheets[4].get('name') != 'STX4':
            raise ValueError('Expected Supplementary Table 4 in sheet five')
        strings = [''.join(n.itertext()) for n in et.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet = et.fromstring(z.read('xl/worksheets/sheet5.xml'))
        rows = []
        for i, row in enumerate(sheet.find('{*}sheetData'), 1):
            if [c.get('r') for c in row] != [f'{letter}{i}' for letter in 'ABCDEFGHI']:
                raise ValueError(f'Unexpected column layout on row {i}')
            rows.append([strings[int(c.findtext('{*}v'))] if c.get('t') == 's' else c.findtext('{*}v') for c in row])
        return rows


def read(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(test, msg):
    if not test:
        raise ValueError(msg)


def audit(rows):
    groups = {}
    for row in rows:
        groups.setdefault((row["trait"], row["gene"], row["mask"]), []).append(row)
    effects = []
    for key, members in sorted(groups.items()):
        full, = [r for r in members if r["omitted"] == "NA"]
        drops = [r for r in members if r["omitted"] != "NA"]
        require(sum(int(x["lost"]) for x in drops) == int(full["carriers"]), f"Loss mismatch {key}")
        peak = max(drops, key=lambda x: abs(float(x["delta_beta"])))
        effects.append(dict(trait=key[0], gene=key[1], mask=key[2], carriers=int(full["carriers"]),
                            omissions=len(drops), zero_lost=sum(int(x["lost"]) == 0 for x in drops),
                            max_lost=max(int(x["lost"]) for x in drops), full_p=float(full["probability"]),
                            max_p=max(float(x["probability"]) for x in drops),
                            peak_variant=peak["omitted"], peak_change=float(peak["delta_beta"])))
    return dict(sheet="STX4", sha256=WORKBOOK, rows=len(rows), masks=len(effects), summaries=effects,
                bmi_full_df=sorted({int(r["df"]) for r in rows if r["trait"] == "BMI" and r["omitted"] == "NA"}),
                max_stat_error=max(float(x["statistic_error"]) for x in rows),
                by_trait={trait: dict(rows=len(part), full=sum(r["omitted"]=="NA" for r in part),
                    max_logp_error=max(float(x["log_p_error"]) for x in part),
                    fixed_df_max_logp_error=max(float(x["fixed_df_log_p_error"]) for x in part),
                    fixed_df_mismatches=sum(float(x["fixed_df_log_p_error"]) > 1e-10 for x in part))
                    for trait in ("BMI", "T2D") if (part := [r for r in rows if r["trait"] == trait])})


def compare(expected, observed):
    errors = Counter()
    numeric = ("beta", "se", "p", "statistic", "log_p", "delta_beta")
    for x, y in zip(expected, observed, strict=True):
        require(y["status"] == "OK", str(y))
        for key in x:
            if key in numeric:
                delta = abs(float(x[key])-float(y[key]))
                require(math.isfinite(delta) and delta < 1e-8, f"{key} difference {delta} for {y}")
                errors[key] = max(errors[key], delta)
            else:
                require(x[key] == y[key], f"{key}: {x[key]} vs {y[key]}")
    return dict(rows=len(observed), max_abs=dict(errors), numeric_fields=len(numeric)*len(observed),
                complete=int(observed[0]["n"]), min_n=min(int(r["n"]) for r in observed),
                overlaps=sum(int(r["overlapping_carriers"])>0 for r in observed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--workbook", type=Path)
    args = parser.parse_args()
    d = args.out
    d.mkdir()
    ref = d/"reference"
    cmd = [args.rscript, "--vanilla", Path(__file__).with_name("reference.R"), ref]
    if args.workbook:
        require(hashlib.sha256(args.workbook.read_bytes()).hexdigest() == WORKBOOK, "Check R009 supplement version")
        with (d/"STX4.tsv").open("x", encoding="utf-8", newline="") as f:
            csv.writer(f, delimiter="\t").writerows(read_stx4(args.workbook))
        cmd.append(d/"STX4.tsv")
    else:
        print("WARNING. Skipping the R009 audit. Supply --workbook with the original supplement.")
    subprocess.run(cmd, check=True)
    results = dict(controls={}, study=audit(read(ref/"stx4-check.tsv")) if args.workbook else None)
    fields = ["age", "age2", "sex", "age_sex"] + [f"pc{i}" for i in range(1,21)]
    common = [args.java, "-jar", args.jar, "r-stats", "lovo", "--no-config", "--no-log",
              "--samples", ref/"samples.tsv", "--carriers", ref/"carriers.tsv", "--masks", ref/"masks.tsv",
              "--batch", "batch", "--covariates", ",".join(fields)]
    for trait, family in [("BMI","gaussian"), ("T2D","binomial")]:
        for mode in ("recode", "exclude"):
            tag = trait+"-"+mode
            flags = [*common, "--response", trait, "--family", family, "--omission", mode]
            subprocess.run([*flags, "--out", d/tag], check=True)
            rows = read(d/tag/"results.tsv")
            require(all(r["omission"] == mode for r in rows) and len(rows) == 18, tag)
            results["controls"][tag] = compare(read(ref/(tag+".tsv")), rows)
    for key, value, code in [("--carriers", d/"missing.tsv", 3), ("--response", "absent", 2),
                             ("--omission", "guess", 2)]:
        command = flags.copy()
        command[command.index(key)+1] = value
        path = d/("bad"+key)
        test = subprocess.run([*command,"--out",path], capture_output=True)
        require(test.returncode == code and not (path/"results.tsv").exists(), key)
        require(("SKIP3" if code == 3 else "FAIL2") in (path/"WARNINGS.md").read_text(encoding="utf-8"), key)
    (d/"checks.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
