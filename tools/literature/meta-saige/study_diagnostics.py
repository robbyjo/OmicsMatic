"""Check all original out-of-range field values against both native commands' diagnostics."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

from study_packaged import batch, digest, offsets


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "scan", "combine", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    fname = "invalid-p-values.tsv"
    scan = a.scan / fname
    combine = a.combine / fname
    assert digest(scan) == digest(combine)
    index = offsets(scan)
    assert index[0] == ["phenotype", "CHR", "GENE", "mask", "original_token"]
    counts = Counter()
    maximum = None
    for f in sorted(a.refs.glob("meta_*_all.txt")):
        trait = f.name[5:-8]
        found = {}
        for r in batch(scan, index, trait):
            key = (r["CHR"], r["GENE"], r["mask"])
            if key in found:
                raise ValueError(f"Repeated diagnostic {(trait, key)}")
            found[key] = r["original_token"]
        with f.open() as source:
            for r in csv.DictReader(source, delimiter="\t"):
                n = float(r["pval"])
                if 0 <= n <= 1:
                    continue
                key = (r["CHR"], r["GENE"], r["mask"])
                assert found.pop(key) == r["pval"]
                counts["reported" if key[2]=="cauchy" else "component"] += 1
                counts["above_one" if n>1 else "below_zero" if n<0 else "nonfinite"] += 1
                if maximum is None or (math.isfinite(n) and n > maximum["numeric"]):
                    maximum = dict(phenotype=trait, chromosome=key[0], gene=key[1], mask=key[2], token=r["pval"], numeric=n)
        if found:
            raise ValueError(f"Unexplained diagnostics in {trait}")
        counts["phenotypes_checked"] += 1
    assert counts["phenotypes_checked"] == 83
    a.out.write_text(json.dumps(dict(status="PASS", original_field_counts=dict(counts), max_out_of_range=maximum,
                 both_diagnostics_sha256=digest(scan), identical_files=True), indent=2) + "\n")


if __name__ == "__main__":
    main()
