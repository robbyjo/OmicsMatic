# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Table S2 screening and regional results using exact integer bit counts."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path
import subprocess
from prepare import digest, prepare, SHEET, write

PANEL = "population.panel"
REGION = "P193-S2-rsid.vcf.gz"
NINE = "phase3-xab2.vcf"
CHECKSUMS = {
    PANEL: "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858",
    REGION: "dff47f6bb01d386373c29bcd600ed9e15f76c92ee69e412dabb44c7c9b0e11d8",
    NINE: "ab658d48af7875ccf6c19f242671ea7b5710dbd63b3c779d59024ebe2f94a61e",
}
INDEX = "rs4134826"


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def panel(path):
    # Construct two independent allele bit planes across donors. This comparison
    # is specific to the complete, phased public calls in these two files.
    sites, bad = {}, set()
    samples = []
    with (gzip.open if path.name.endswith(".gz") else open)(path, "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                samples = fields[9:]
                assert len(samples) == len(set(samples)) == 2504
                continue
            marker = fields[2]
            assert marker not in sites and marker not in bad and fields[0] == "19"
            if "," in fields[4]:
                bad.add(marker)
                continue
            gt = fields[8].split(":").index("GT")
            calls = [x.split(":")[gt] for x in fields[9:]]
            assert len(calls) == len(samples) and set(calls) <= {"0|0", "0|1", "1|0", "1|1"}
            sites[marker] = tuple(int("".join(c[i] for c in calls), 2) for i in (0, 2))
    return samples, sites, bad


def reference(a, b, mask, phased):
    x, y = a[0] & mask, a[1] & mask
    u, v = b[0] & mask, b[1] & mask
    n = mask.bit_count() * (2 if phased else 1)
    sx, sy = x.bit_count()+y.bit_count(), u.bit_count()+v.bit_count()
    xx, yy, xy = sx, sy, (x & u).bit_count()+(y & v).bit_count()
    if not phased:
        xx += 2*(x & y).bit_count()
        yy += 2*(u & v).bit_count()
        xy += (x & v).bit_count()+(y & u).bit_count()
    denom = (n*xx-sx**2)*(n*yy-sy**2)
    return None if not denom else Fraction((n*xy-sx*sy)**2, denom)


def launch(args, name, vcf, inputs, extra=(), targets=None):
    dest = args.out/name
    command = [args.java, "-jar", args.jar, "vcftools", "ld-screen", "--mode", "both",
               "--window-bp", "all", "--write-all", "true", "--input", args.refs/vcf,
               "--queries", inputs/"queries.tsv", "--targets", targets or inputs/"targets.tsv",
               "--out", dest, "--no-log", "--no-config", *extra]
    subprocess.run(command, check=True)
    assert (dest/"WARNINGS.md").exists() and (dest/"manifest.yaml").exists()
    return dest


def compare(dest, sites, mask, expected):
    checks, same, scores = 0, 0, {}
    statuses = Counter()
    hits = set()
    found = set()
    for row in rows(dest/"pairs.tsv"):
        a, b = row["ID1"], row["ID2"]
        assert (a, b) not in found
        found.add((a, b))
        if a == b:
            assert row["RELATION"] == "same_id" and row["GENO_R2"] == row["HAP_R2"] == "NA"
            hits.add((a, b))
            same += 1
            continue
        assert row["RELATION"] == "ld" and int(row["N_INDV"]) == mask.bit_count()
        flags = []
        for mode in ("GENO", "HAP"):
            actual = float(row[mode+"_R2"])
            real = reference(sites[a], sites[b], mask, mode == "HAP")
            if real is None:
                assert math.isnan(actual) and row[mode+"_PASS"] == "NA"
                statuses["undefined_estimates"] += 1
                flags.append(False)
                continue
            assert math.isclose(actual, float(real), rel_tol=2e-14, abs_tol=1e-15), (a, b, mode)
            passed = real > Fraction(4, 5)
            assert row[mode+"_PASS"] == str(passed).lower()
            if b == INDEX:
                scores.setdefault(a, {})[mode] = actual
            flags.append(passed)
            checks += 1
        if any(flags):
            hits.add((a, b))
        statuses[("neither", "phased_only", "dosage_only", "both")[2*flags[0]+flags[1]]] += 1
    assert found == expected
    links = rows(dest/"links.tsv")
    assert len(links) == len(hits) and {(r["ID1"], r["ID2"]) for r in links} == hits
    return dict(donors=mask.bit_count(), comparisons=checks, direct=same,
                threshold_groups=dict(statuses), xab2=scores)


def validate(args):
    for name, sha in CHECKSUMS.items():
        assert digest(args.refs/name) == sha
    inputs = args.out/"input"
    table = prepare(args.refs/SHEET, inputs)
    assert (table["grouped_events"], table["traits"], table["direct_occurrences"]) == (1369, 1229, 1492)
    published = rows(inputs/"reported.tsv")
    xab2, = [r for r in rows(inputs/"source.tsv") if r["ID2"] == INDEX]
    assert xab2["GENE"] == "XAB2" and xab2["PMID"] == "33067605" and xab2["TRAIT"] == "Resistin levels"
    queries = set(xab2["QUERY_IDS"].split(","))
    assert len(queries) == 8 and len(xab2["EVENT"].split(",")) == 2
    index_pairs = {(a, INDEX) for a in queries}
    roster = rows(args.refs/PANEL)
    groups = {r["sample"]: r["super_pop"] for r in roster}
    assert len(groups) == len(roster) == 2504
    results = {}
    for filename in (REGION, NINE):
        samples, sites, excluded = panel(args.refs/filename)
        assert set(samples) == set(groups)
        assert (len(sites), len(excluded)) == ((516, 3) if filename == REGION else (9, 0))
        result = {}
        for group in ["ALL", "AFR", "AMR", "EAS", "EUR", "SAS"]:
            selected = [s for s in samples if group == "ALL" or groups[s] == group]
            mask = int("".join(str(int(group == "ALL" or groups[s] == group)) for s in samples), 2)
            extra = ["--reported", inputs/"reported.tsv"]
            if group != "ALL":
                subset = args.out/(filename+"-"+group+".txt")
                subset.write_text("\n".join(reversed(selected))+"\n", encoding="utf8")
                extra.extend(["--keep", subset])
            dest = launch(args, filename+"-"+group, filename, inputs, extra)
            numbers = compare(dest, sites, mask, index_pairs)
            audit = rows(dest/"reported.tsv")
            assert len(audit) == len(published)
            for row, original in zip(audit, published, strict=True):
                assert all(row[k] == original[k] for k in ("ROW", "ID1", "ID2"))
                if row["ROW"] != xab2["ROW"]:
                    assert row["STATUS"] == "unavailable"
                    continue
                score = numbers["xab2"][row["ID1"]]
                assert all(float(row[k+"_R2"]) == score[k] for k in ("GENO", "HAP"))
                assert row["STATUS"] == ("linked" if max(score.values()) > .8 else "below")
            numbers["reported"] = dict(Counter(row["STATUS"] for row in audit))
            assert numbers["reported"]["unavailable"] == 18498
            assert Counter(r["STATUS"] for r in rows(dest/"markers.tsv")) == {"missing": 6508, "ok": 9}
            result[group] = numbers
        results[filename] = result
        if filename == REGION:
            # All regional records as targets form a separate computational control.
            # The synthetic labels in this check are not GWAS associations.
            targets = args.out/"region.tsv"
            write(targets, "ID\tTRAIT", [(k, "regional control") for k in sorted(set(sites) | excluded)])
            dest = launch(args, "region", filename, inputs, targets=targets)
            control = compare(dest, sites, (1 << len(samples))-1, {(q, k) for q in queries for k in sites})
            assert {r["ID"] for r in rows(dest/"markers.tsv") if r["STATUS"] == "multiallelic"} == excluded
            assert control["direct"] == len(queries)
    assert results[NINE] == results[REGION]
    assert results[NINE]["ALL"]["threshold_groups"] == {"neither": 4, "dosage_only": 1, "both": 3}
    return dict(scope="Independent 1000 Genomes Phase 3 XAB2 comparisons. The paper used GTEx. No GTEx genotypes or numeric LD values are provided by Table S2.",
                sources=CHECKSUMS, sheet=table, xab2_row=xab2["ROW"], panel_results=results[REGION],
                matched_both_panels=True, regional_control=control, scripts={n: digest(Path(__file__).with_name(n))
                    for n in ["verify.py", "prepare.py"]})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "java", "jar", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    checked = validate(args)
    with (args.out/"checks.json").open("x", encoding="utf8") as report:
        json.dump(checked, report, indent=2, allow_nan=False, sort_keys=True)
        report.write("\n")
