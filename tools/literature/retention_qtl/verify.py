# SPDX-License-Identifier: GPL-3.0-or-later
"""Check SIRI screening against independent R controls and published P193 leads against Table S1."""
import argparse
import collections
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from public import supplement, digest

ARCHIVES = {
    "Brain_Amygdala": "506f42c3fbbd5a96aa404234446d14a6814244a66b65d4429328bf3c9d562378",
    "Heart_Left_Ventricle": "ae015a8d9473700a6f94887a43992f6a8996be48a29a5f9215c94f51ea7816f4",
    "Thyroid": "9bba58fd9fe42ce0ad48c392b039389f339faa24e3e72cb7a216b145325f22b7",
}
ROOT = Path(__file__).resolve().parent


def rows(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def execute(args, source, data, dest, *flags, expected=0):
    p = subprocess.run([args.java, "-Xmx768m", "-jar", args.jar, "study-stats", "retention-qtl",
                        "--source", source, "--input", data, "--out", dest, "--no-config", "--no-log",
                        *flags], timeout=900)
    assert p.returncode == expected, dest
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
    if expected:
        assert not any(dest.glob("*.tsv"))
        assert ("SKIP3" if expected == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text()


def controls(args):
    data = args.out / "simulation"
    subprocess.run([args.rscript, "--vanilla", ROOT / "compare.R", data],
                   env=dict(os.environ, LC_ALL="C", LANG="C"), check=True)
    checks = {}
    for mode, count in (("junction", 223), ("body", 276)):
        dest = args.out / mode
        flags = ["--measure", mode, "--samples", data / "samples.tsv", "--genotypes", data / "genotypes.tsv",
                 "--indels", data / "indels.bed", "--covariates", data / "covariates.tsv"]
        execute(args, "siri", data / "intron.PI.txt", dest, *flags)
        filters = rows(dest / "filter.tsv")
        exp = rows(data / f"expected-{mode}-filter.tsv")
        assert len(exp) == len(filters) == 17
        for ref, actual in zip(exp, filters, strict=True):
            for k in ("intron", "pass"):
                assert ref[k] == actual[k]
            for k in ("mean_inc", "mean_skip", "q10", "q90"):
                if ref[k] == "NA":
                    assert actual[k] == "NA"
                else:
                    assert math.isclose(float(ref[k]), float(actual[k]), rel_tol=1e-12, abs_tol=1e-14)
        expected = rows(data / f"expected-{mode}.tsv")
        fits = rows(dest / "fits.tsv")
        keyed = {(r["intron"], r["variant"]): r for r in fits}
        assert len(expected) == len(fits) == len(keyed) == count
        max_error = collections.Counter()
        minima = collections.defaultdict(list)
        for row in expected:
            x = keyed[(row["intron"], row["variant"])]
            assert x["status"] == x["adj_status"] == "ok"
            for prefix in ("", "adj_"):
                assert row[prefix+"n"] == x[prefix+"n"]
                for field in ("beta", "se", "p"):
                    name = prefix+field
                    a, b = float(row[name]), float(x[name])
                    assert math.isclose(a, b, rel_tol=1e-10, abs_tol=0 if field == "p" else 1e-13)
                    metric = abs(a-b)/abs(a) if field == "p" else abs(a-b)
                    max_error[name] = max(max_error[name], metric)
            _, a, b, _ = row["intron"].split("_")
            pos = int(row["variant"].split("_")[1])
            minima[row["intron"]].append((float(row["p"]), abs(int(a)+int(b)-2*pos), row["variant"]))
        leads = rows(dest / "leads.tsv")
        assert len(leads) == len(minima) == 6
        for row in leads:
            ranking = minima[row["intron"]]
            p, dist, key = min(ranking)
            assert row["variant"] == key and row["status"] == "ok"
            assert float(row["distance"]) == dist/2 and int(row["minimum_p_ties"]) == sum(v[0] == p for v in ranking)
        checks[mode] = dict(introns=len(filters), eligible=len(leads), pairs=count, adjusted=count,
                            max_errors_p_relative_others_absolute=dict(max_error),
                            sha256={p.name: digest(p) for p in sorted(dest.glob("*.tsv"))})
    # A bad donor in the last genotype row tests rollback even after successful fits.
    donor = (data / "genotypes.tsv").read_text()
    bad = data / "bad.tsv"
    bad.write_text(donor.rstrip().rsplit("\t", 1)[0]+"\t3\n")
    flags[5] = bad
    execute(args, "siri", data / "intron.PI.txt", args.out / "bad-genotype", *flags, expected=2)
    flags[5] = data / "genotypes.tsv"
    flags[7] = data / "absent.bed"
    execute(args, "siri", data / "intron.PI.txt", args.out / "missing-mask", *flags, expected=3)
    flags[7] = data / "indels.bed"
    bad.write_text(donor.replace("d001", "unmatched"))
    flags[5] = bad
    execute(args, "siri", data / "intron.PI.txt", args.out / "wrong-id", *flags, expected=2)
    return checks


def gene_cells(path, table, discrepancies):
    # Preserve the numeric XML and the independent figure token, without assigning a gene.
    tag = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    found = []
    keys = list(table)
    with zipfile.ZipFile(path) as z:
        styles = ET.fromstring(z.read("xl/styles.xml")).find(tag+"cellXfs")
        for _, row in ET.iterparse(z.open("xl/worksheets/sheet1.xml")):
            if row.tag != tag+"row":
                continue
            i = int(row.get("r"))
            for cell in row.iter(tag+"c"):
                if cell.get("r") != f"C{i}" or cell.findtext(tag+"v") != "45903":
                    continue
                fmt = int(styles[int(cell.get("s", "0"))].get("numFmtId"))
                tissue, intron, variant = keys[i-7]
                assert cell.get("t", "n") == "n" and fmt == 16
                assert any((r["tissue"], r["intron"], r["variant"]) == (tissue, intron, variant)
                           for r in discrepancies)
                found.append(dict(cell=cell.get("r"), numeric_value=45903, format_id=fmt,
                                  tissue=tissue, intron=intron, variant=variant))
            row.clear()
    assert [r["cell"] for r in found] == ["C4590", "C18431"]
    return found


def archive(args, name, table):
    data = args.refs / (name+".tar.gz")
    assert digest(data) == ARCHIVES[name]
    dest = args.out / name
    execute(args, "zenodo", data, dest)
    wanted = {i: (v, x[1], x[0]) for (t, i, v), x in table.items() if t == name}
    full = rows(dest / "leads.tsv")
    all_leads = {r["intron"]: r for r in full}
    assert len(all_leads) == len(full)
    selected = {k: r for k, r in all_leads.items() if r["below_cutoff"] == "true"}
    rejected = rows(dest / "rejected.tsv")
    assert sum(int(r["rejected"]) for r in full) == len(rejected)
    affected = {r["intron"] for r in rejected}
    assert all((x["intron"] in affected) == (x["status"] in ("partial", "no_valid_test")) for x in full)
    discrepancies = []
    exact = 0
    for key, (reported, p, gene) in wanted.items():
        row = all_leads[key]
        if key in selected and row["variant"] == reported and float(row["p"]) == p:
            exact += 1
            continue
        discrepancies.append(dict(intron=key, gene=gene, reported_variant=reported, reported_p=p,
                                  observed_variant=row["variant"], observed_p=row["p"], status=row["status"],
                                  rejected=int(row["rejected"]), reported_id_in_rejections=any(
                                      r["intron"] == key and reported in r["original"].split("\t") for r in rejected)))
    assert not selected.keys()-wanted.keys()
    expected = {"Brain_Amygdala": (179, 178, 2142), "Heart_Left_Ventricle": (414, 412, 3676),
                "Thyroid": (1524, 1523, 4424)}
    assert (len(wanted), exact, len(rejected)) == expected[name]
    assert all(item["status"] == "partial" for item in discrepancies)
    # public.py verifies the single-strand keys against the complete Figure S4 table.
    def roster(introns):
        return dict(rows=len(introns), printed_zero_p=sum(wanted[k][1] == 0 for k in introns),
                    rejected_input_lines_present=len(introns & affected),
                    matching_leads=len(introns - {d["intron"] for d in discrepancies}))

    rosters = dict(all_table_s1=roster(set(wanted)), figure_s4=roster({k for k in wanted if "," not in k}))
    assert rosters["figure_s4"]["rows"] == {"Brain_Amygdala": 179, "Heart_Left_Ventricle": 409,
                                            "Thyroid": 1494}[name]
    return dict(rosters=rosters, intron_files=len(full), accepted_rows=sum(int(r["valid"]) for r in full),
                empty_files=sum(r["status"] == "no_tests" for r in full),
                rejected_rows=len(rejected), affected_introns=len(affected),
                rejection_reasons=dict(collections.Counter(r["reason"] for r in rejected)),
                published=len(wanted), selected=len(selected), matching_variant_and_p=exact,
                exact_matches_without_rejected_rows=sum(k not in affected for k in selected),
                differences=discrepancies, source_sha256=ARCHIVES[name],
                sha256={p.name: digest(p) for p in sorted(dest.glob("*.tsv"))})


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("refs", "rscript", "java", "jar", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    report = dict(jar_sha256=digest(args.jar), controls=controls(args), archives={})
    subprocess.run([sys.executable, "-B", ROOT / "public.py", args.refs, args.rscript, args.java,
                    args.jar, args.out / "figures"], check=True)
    table = supplement(args.refs / "P193-mmc2.xlsx")
    for name in ARCHIVES:
        report["archives"][name] = archive(args, name, table)
    report["public"] = json.loads((args.out / "figures/public.json").read_text())
    report["gene_cells"] = gene_cells(args.refs / "P193-mmc2.xlsx", table, report["public"]["figure_s4"]["gene_disagreements"])
    report["scripts"] = {s: digest(ROOT / s) for s in ("verify.py", "compare.R", "public.py")}
    with (args.out / "checks.json").open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
