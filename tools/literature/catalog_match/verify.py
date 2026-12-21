"""Independent replay of the published count tables against date-pinned GWAS Catalog releases."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
WINDOW = 1_000_000
GWS = Decimal("5e-8")
R2 = Decimal("0.1")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path, *, literal=False):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE if literal else csv.QUOTE_MINIMAL)


def require(test, detail):
    if not test:
        raise ValueError(detail)


def european(path):
    by_study = defaultdict(set)
    for r in read(path, literal=True):
        if r["STAGE"] == "initial":
            by_study[r["STUDY ACCESSION"]].update(
                part.strip() for part in r["BROAD ANCESTRAL CATEGORY"].split(","))
    return {s for s, groups in by_study.items() if groups == {"European"}}


def select(r, mode, allowed):
    if mode == "gxe":
        if r["test"] != "G×E interaction" or Decimal(r["p"]) >= GWS:
            return None
        return r["chrom"], int(r["pos"]), r["pubmed"], "NA", Decimal(r["p"]), {r["trait"]}
    study = r["STUDY ACCESSION"]
    if not study or study == "NA" or study != study.strip():
        return None
    if mode == "cnv" and study not in allowed:
        return None
    try:
        p = Decimal(r["P-VALUE"])
    except ArithmeticError:
        return None
    if not p.is_finite():
        return None
    if p <= 0 or (p > Decimal("1e-5") if mode == "cnv" else p >= GWS):
        return None
    chrom, pos, snp = r["CHR_ID"].removeprefix("chr"), r["CHR_POS"], r["SNPS"]
    if chrom not in [str(i) for i in range(1, 23)]+["X", "Y", "MT"] or not re.fullmatch("[0-9]+", pos):
        return None
    if not 0 < int(pos) <= 2147483647:
        return None
    terms = set()
    if mode == "cnv":
        if not re.fullmatch(r"rs[0-9]+", snp) or r["CNV"] != "N":
            return None
    else:
        if not snp or snp.strip() != snp or snp == "NA" or re.search(";|,| x ", snp):
            return None
        uris = [s.strip() for s in r["MAPPED_TRAIT_URI"].split(",")]
        labels = r["MAPPED_TRAIT"]
        names = [s.lstrip() for s in labels.split(",")] if len(uris) > 1 else [labels]
        if len(uris) != len(names) or not all(uris) or not all(names):
            return None
        terms = set(names)
    return chrom, int(pos), study, snp, p, terms


def verify(mode, inputs, refs, result, catalog):
    queries = {q["id"]: q for q in read(inputs / f"{mode}.tsv")}
    require(len(queries) == {"tpmi": 2656, "cnv": 124, "gxe": 100}[mode], "Unexpected query count")
    mapping = defaultdict(set)
    for row in read(inputs / "mapping.tsv"):
        mapping[row["trait"]].add(row["term"])
    pairs = {(r["id"], r["snp"]): Decimal(r["r2"]) for r in read(inputs / "ld.tsv")} if mode == "cnv" else {}
    allowed = european(refs / "ancestry.tsv") if mode == "cnv" else set()
    # This control uses fixed spatial bins, independent of Java's interval index.
    bins = defaultdict(list)
    for key, q in queries.items():
        for b in range((int(q["start"])-WINDOW)//WINDOW, (int(q["end"])+WINDOW)//WINDOW+1):
            bins[q["chrom"], b].append(key)
    observed = {}
    for r in read(result / "matches.tsv"):
        key = (r["id"], int(r["catalog_line"]))
        require(key not in observed, f"Duplicate query and association {key}")
        observed[key] = (r["study"], r["snp"], r["chrom"], int(r["pos"]), int(r["distance_bp"]),
                         Decimal(r["catalog_p"]), Decimal(r["r2"]) if r["r2"] != "NA" else None)
    expected = defaultdict(list)
    represented = set()
    excluded = {int(r["catalog_line"]) for r in read(result / "skipped.tsv")}
    count, passed = 0, 0
    for index, r in enumerate(read(catalog, literal=True), 2):
        count += 1
        hit = select(r, mode, allowed)
        if hit is None:
            require(index in excluded, f"Unaccounted exclusion {mode} line {index}")
            excluded.remove(index)
            continue
        passed += 1
        chrom, pos, study, snp, p, terms = hit
        represented.update(terms)
        for key in bins.get((chrom, pos//WINDOW), ()):
            q = queries[key]
            distance = abs(pos - min(max(pos, int(q["start"])), int(q["end"])))
            if distance > WINDOW or (mode == "tpmi" and terms.isdisjoint(mapping[q["trait"]])):
                continue
            ld = pairs.get((key, snp))
            identity = key, index
            require(observed.pop(identity, None) == (study, snp, chrom, pos, distance, p, ld),
                    f"Different or absent association {identity}")
            expected[key].append((study, snp, ld, q["trait"] in terms))
    require(not excluded and not observed, "Unexpected additional reference rows")
    summary, = read(result / "summary.tsv")
    require(int(summary["accepted_rows"]) == passed and int(summary["catalog_rows"]) == count, "Counts")
    statuses = Counter()
    comparisons = defaultdict(Counter)
    ids = set()
    for record in read(result / "signals.tsv"):
        key = record["id"]
        require(key not in ids, f"Duplicate output {key}")
        ids.add(key)
        q = queries[key]
        hits = expected[key]
        variants = {snp for _, snp, _, _ in hits}
        with_ld = {snp: ld for _, snp, ld, _ in hits if ld is not None}
        peak = max(with_ld.values(), default=None)
        require(int(record["association_rows"]) == len(hits), key)
        require(int(record["studies"]) == len({h[0] for h in hits}), key)
        if mode == "gxe":
            require(int(record["same_label_rows"]) == sum(h[3] for h in hits), key)
        else:
            require(int(record["variants"]) == len(variants) and int(record["variants_with_ld"]) == len(with_ld), key)
            require(Decimal(record["max_r2"]) == peak if with_ld else record["max_r2"] == "NA", key)
        status = "NO_MATCH_IN_INPUTS"
        if mode == "tpmi" and not mapping[q["trait"]]:
            status = "NO_TRAIT_MAPPING"
        elif mode == "tpmi" and not (mapping[q["trait"]] & represented):
            status = "TERM_ABSENT_FROM_REFERENCE"
        elif hits:
            if mode == "gxe":
                status = "INTERACTION_IN_WINDOW"
            elif peak is not None and peak >= R2:
                status = "MATCH_R2_GE_0.1"
            elif len(with_ld) < len(variants):
                status = "MATCH_LD_INCOMPLETE"
            else:
                status = "MATCH_ALL_R2_LT_0.1"
        require(record["status"] == status, f"{key} expected {status}")
        statuses[status] += 1
        if mode == "tpmi":
            comparisons[q["reported"] or "blank"][status] += 1
    require(ids == set(queries), "Missing queries")
    return dict(statuses=statuses, by_reported_label=comparisons, catalog_rows=count, accepted=passed,
                query_count=len(ids), matched_rows=sum(map(len, expected.values())), eligible_studies=len(allowed),
                table_sha256={p.name: sha(p) for p in sorted(result.glob("*.tsv"))})

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    refs, inputs = opts.refs.resolve(), opts.inputs.resolve()
    pins = json.loads((HERE/"references.json").read_text())
    for name, item in pins.items():
        path = refs/name
        require(path.stat().st_size == item["bytes"] and sha(path) == item["sha256"], f"Reference mismatch {name}")
    report = json.loads((inputs/"prepare.json").read_text())
    for name, item in report["outputs"].items():
        require(sha(inputs/name) == item["sha256"], f"Prepared file changed {name}")
    comparison = {}
    with tempfile.TemporaryDirectory() as folder:
        for mode, catalog, args in (
                ("tpmi", refs/"march.tsv", ["--release", "2024-03-11", "--build", "GRCh38",
                                           "--mapping", inputs/"mapping.tsv"]),
                ("cnv", refs/"september.tsv", ["--release", "2024-09-13", "--build", "GRCh38",
                                              "--ancestry", refs/"ancestry.tsv", "--ld", inputs/"ld.tsv"]),
                ("gxe", inputs/"curated.tsv", ["--release", "R040-S7", "--build", "GRCh37",
                                                "--radius", str(WINDOW)])):
            dest = Path(folder)/mode
            subprocess.run([opts.java, "-Xmx1500m", "-jar", opts.jar.resolve(), "catalog-match", mode,
                            "--input", inputs/f"{mode}.tsv", "--catalog", catalog, *args, "--out", dest],
                           cwd=folder, check=True)
            comparison[mode] = verify(mode, inputs, refs, dest, catalog)
    with opts.out.open("x") as output:
        json.dump(dict(status="PASS", jar_sha256=sha(opts.jar), cases=comparison,
                       pins_sha256=sha(HERE/"references.json"), inputs=report["outputs"]), output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
