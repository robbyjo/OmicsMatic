"""Reconstruct marginal UK Biobank profiles from the captured public field pages."""
import argparse
import csv
import io
import re
import tarfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock-tar", type=Path, required=True)
    parser.add_argument("--fields-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tarfile.open(args.stock_tar) as package:
        metadata = csv.DictReader(io.StringIO(package.extractfile(
            "ukbnmr/inst/extdata/nmr_info.csv").read().decode()))
        fields = {row["Biomarker"]: row["UKB.Field.ID"] for row in metadata}
        source = package.extractfile("ukbnmr/R/compute_biomarkers_internal.R").read().decode()
    functions = [source.split("nightingale_composite_biomarker_compute <-")[0],
                 source.split("extended_ratios_compute <-")[1]]
    formulas = [re.findall(r"x\[, (\w+) := (\w+) / (\w+)( \* 100)?\]", s) for s in functions]
    names = sorted({name for group in formulas for _, a, b, _ in group for name in (a, b)})
    if [len(group) for group in formulas] != [81, 76] or len(names) != 119:
        raise ValueError("Unexpected formula set in the package source")
    patterns = {
        "baseline_mean": r"<li>Mean = ([0-9eE+.,-]+)</li>",
        **{profile: r"<td>" + label + r"</td><td>([0-9eE+.,-]+)</td>"
           for profile, label in [("baseline_median", "Median"),
                                  ("baseline_D1", "Decile 1"), ("baseline_D9", "Decile 9")]}}
    rows = {profile: [] for profile in patterns}
    for name in names:
        field = fields[name]
        html = (args.fields_dir / ("field-" + field + ".html")).read_text(encoding="utf-8")
        baseline = html.split(">Instance 0</a>", 1)[1].split(">Instance 1</a>", 1)[0]
        for profile, pattern in patterns.items():
            match = re.search(pattern, baseline)
            if not match:
                raise ValueError(f"{field}: missing {profile} for {name}")
            rows[profile].append(float(match.group(1).replace(",", "")))
    with args.output.open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["profile", *names])
        writer.writerows([profile, *values] for profile, values in rows.items())


if __name__ == "__main__":
    main()
