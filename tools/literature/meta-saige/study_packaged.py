"""Run both packaged native operations on P106 and compare every row with independent Python and original R."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess

from study_compare import ACROSS, EXOME


def offsets(path):
    """Index phenotype batches only; process each phenotype independently of locale-specific file order."""
    result = {}
    with path.open("rb") as f:
        head = f.readline().decode().rstrip("\r\n").split("\t")
        last = None
        while True:
            offset = f.tell()
            line = f.readline()
            if not line:
                break
            trait = line.split(b"\t", 1)[0].decode()
            if trait != last:
                if trait in result:
                    raise ValueError(f"Noncontiguous phenotype {trait} in {path}")
                result[trait] = offset
                last = trait
    return head, result


def batch(path, index, trait):
    head, starts = index
    with path.open("rb") as f:
        f.seek(starts[trait])
        for line in f:
            fields = line.decode().rstrip("\r\n").split("\t")
            if fields[0] != trait:
                break
            yield dict(zip(head, fields, strict=True))


def number(raw):
    return math.nan if raw in {"NA", "NaN", "nan"} else float(raw)


def read_tsv(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def digest(path):
    with path.open("rb") as f:
        return sha256(f.read()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "refs", "independent", "upstream", "work", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    a.work.mkdir()
    manifest = a.work / "tables.tsv"
    files = sorted(a.refs.glob("meta_*_all.txt"))
    if len(files) != 83:
        raise ValueError("Expected all 83 source tables")
    manifest.write_text("phenotype\tfile\n" + "".join(f"{file.name[5:-8]}\t{file.resolve()}\n" for file in files))
    scan = a.work / "scan"
    combined = a.work / "combined"
    outputs = {}
    for op, path in [("scan-results", scan), ("combine-masks", combined)]:
        cmd = ["java", "-Xmx1400m", "-XX:ActiveProcessorCount=2", "-jar", str(a.jar), "meta-saige", op,
               "--tables", str(manifest), "--out", str(path)]
        with (a.work / (op + ".log")).open("w") as log:
            run = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
        if run.returncode != 0:
            raise ValueError(f"{op} exited {run.returncode}; see its log")
        outputs[op] = {f.name: digest(f) for f in sorted(path.glob("*")) if f.is_file()}
    expected_index = offsets(a.independent)
    source_index = offsets(a.upstream)
    product = combined / "combined.tsv"
    java_index = offsets(product)
    inputs = {p.name[5:-8] for p in files}
    assert all(set(ix[1]) == inputs for ix in (expected_index, source_index, java_index))
    hits = {}
    for r in read_tsv(scan / "significant.tsv"):
        key = (r["phenotype"], r["CHR"], r["GENE"])
        if key in hits:
            raise ValueError(f"Repeated significant result {key}")
        hits[key] = (float(r["reported_cauchy"]), r["exome_wide"] == "true", r["phenome_wide"] == "true")
    original_hit_count = len(hits)
    counts = Counter()
    differences = []
    worst_rel = 0.
    for trait in sorted(inputs):
        expected = {(r["chromosome"],r["gene"]): r for r in batch(a.independent, expected_index, trait)}
        official = {(r["CHR"],r["GENE"]): r for r in batch(a.upstream, source_index, trait)}
        assert expected.keys() == official.keys()
        for r in batch(product, java_index, trait):
            key = (r["CHR"], r["GENE"])
            independent = expected.pop(key)
            raw_r = official.pop(key)
            assert r["mask_count"] == independent["components"] == raw_r["mask_count"]
            reported = number(r["reported_cauchy"])
            java = number(r["computed_cauchy"])
            gold = number(raw_r["upstream_recombined"])
            python = number(independent["recombined_p"])
            assert reported == number(independent["deposited_p"])
            if reported < EXOME:
                assert hits.pop((trait, *key)) == (reported, True, reported < ACROSS)
                counts["exome_hits"] += 1
                counts["phenome_hits"] += reported < ACROSS
            counts["reported_gene_values_exact"] += 1
            counts["status_" + r["status"]] += 1
            if math.isnan(gold):
                if not math.isnan(java) or not math.isnan(python):
                    raise ValueError(f"Rejected upstream mask group disagrees at {(trait,key)}")
                counts["same_rejected_groups"] += 1
                continue
            if not math.isfinite(java):
                raise ValueError(f"Unexpected nonfinite packaged probability at {(trait,key)}")
            counts["original_numeric"] += 1
            counts["java_r_bit_equal"] += java == gold
            counts["python_r_bit_equal"] += python == gold
            for label, value in [("java",java),("python",python)]:
                counts[label + "_r_close"] += math.isclose(value, gold, rel_tol=1e-8, abs_tol=8*math.ulp(gold))
            error = abs(java - gold)
            if java != gold:
                rel = error / max(java, gold) if max(java, gold) else 0.
                if rel > worst_rel:
                    worst_rel = rel
                    differences.append(dict(phenotype=trait, chr=key[0], gene=key[1], packaged=java, original=gold))
            counts["recombined_exome_classification_equal"] += (java < EXOME) == (gold < EXOME)
            counts["recombined_phenome_classification_equal"] += (java < ACROSS) == (gold < ACROSS)
        if expected or official:
            raise ValueError(f"Missing packaged gene tests for {trait}")
    if hits:
        raise ValueError("The packaged scan has unexpected additional associations")
    expected_numeric = counts["original_numeric"]
    if any(counts[key] != expected_numeric for key in
           ("java_r_close", "recombined_exome_classification_equal", "recombined_phenome_classification_equal")):
        raise ValueError("Packaged CCT differs from original R in numerical value or threshold classification")

    result = dict(status="PASS", jar_sha256=digest(a.jar), public_phenotypes=len(inputs),
                  reported_hit_rows=original_hit_count, classification_and_numerical_counts=dict(counts),
                  comparison_tolerance="abs <= max(1e-8 * max(abs(a), abs(b)), 8 * ulp(original))",
                  maximum_relative_error=worst_rel, largest_relative_difference=differences[-1:] or [],
                  product_sha256=outputs, independent_python_sha256=digest(a.independent), upstream_cct_sha256=digest(a.upstream))
    a.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
