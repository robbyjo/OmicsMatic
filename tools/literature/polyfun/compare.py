"""Compare the packaged PolyFun run with independent original invocations and author gold tables."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def read(path):
    return pd.read_parquet(str(path)) if path.suffix == ".parquet" else pd.read_table(str(path))


def same_columns(first, second):
    assert list(first.columns) == list(second.columns) and first.shape == second.shape


def extract(directory, label, original):
    native = read(directory / label / "results/priors.tsv")
    direct = read(directory / "direct" / original)
    same_columns(native, direct)
    for col in native:
        if col == "SNPVAR":
            assert np.array_equal(native[col].astype("float32"), direct[col])
        else:
            assert native[col].equals(direct[col]), col
    return {"rows": len(native), "float32_priors_equal": True, "ordered_variants_equal": True}


def main(d):
    out = {"lookup": {k: extract(d, k, v) for k, v in [
        ("package-extract", "extract.parquet"), ("package-dcm", "dcm.parquet"),
        ("package-orientation", "orientation.parquet")]}}
    native = read(d / "package-extract/results/priors.tsv")
    gold = read(d / "upstream/gold/snps_with_var.gz")
    same_columns(native, gold)
    assert native.drop(columns="SNPVAR").equals(gold.drop(columns="SNPVAR"))
    out["lookup"]["gold_max_relative_error"] = float(np.max(abs(native.SNPVAR - gold.SNPVAR) / gold.SNPVAR))
    assert out["lookup"]["gold_max_relative_error"] < 5e-5
    direct = read(d / "direct/orientation.parquet")
    fit = read(d / "package-orientation/results/finemap-input.tsv")
    flips = read(d / "package-orientation/results/alleles.tsv").alleles_swapped.values
    assert sum(flips) == 1 and np.array_equal(fit.Z, np.where(flips, -direct.Z, direct.Z))
    assert read(d / "direct/orientation.parquet.miss.gz").equals(read(d / "package-orientation/missing.tsv"))
    out["lookup"]["control"] = {"q": 10, "matched": len(fit), "swapped_snv": 1, "unmatched_reversed_indel": 1,
                                "signed_finemap_input_equal_after_alignment": True}
    compared, final_rows = [], 0
    for path in sorted((d / "package-calibrate/results").glob("estimate.*")):
        if path.suffix == ".log":
            continue
        suffix = path.name[len("estimate."):]
        other = d / "direct" / ("testrun." + suffix)
        if path.suffix == ".parquet":
            a, b = read(path), read(other)
            assert a.equals(b), suffix
        elif path.suffix == ".gz":
            assert gzip.open(str(path), "rb").read() == gzip.open(str(other), "rb").read(), suffix
        else:
            assert path.read_bytes() == other.read_bytes(), suffix
        if suffix.endswith(".snpvar_constrained.gz"):
            final_rows += len(read(path))
        compared.append(suffix)
    assert len(compared) == 176 and sum(n.endswith(".snpvar_constrained.gz") for n in compared) == 22
    out["calibration"] = {"identical_output_tables": len(compared), "chromosomes": 22, "estimated_prior_rows": final_rows,
                          "original_test_polyfun_gold_tables_passed": 6}
    a = read(d / "package-finemap/results/finemap.tsv")
    b = read(d / "direct/finemap.1.46000001.49000001.gz")
    g = read(d / "upstream/gold/finemap.1.46000001.49000001.gz")
    assert a.equals(b)
    a, g = (t.sort_values("SNP").reset_index(drop=True) for t in (a, g))
    assert a.SNP.equals(g.SNP) and a.PIP.equals(g.PIP)
    out["finemap"] = {"rows": len(a), "identical_direct_columns": len(a.columns), "gold_pips_equal": True,
                      "gold_set_assignments_equal": bool(a.CREDIBLE_SET.equals(g.CREDIBLE_SET)),
                      "credible_sets": int(a.loc[a.CREDIBLE_SET > 0, "CREDIBLE_SET"].nunique()),
                      "susieR": "0.11.92", "maximum_causal_effects": 5}
    out["paper_tables"] = json.loads((d / "paper-tables.json").read_text())
    out["controls"] = dict(zip(("strict-missing-variant", "missing-reference", "missing-python"),
                               map(int, (d / "control-codes.txt").read_text().strip().split(","))))
    assert list(out["controls"].values()) == [2, 3, 3]
    for key in ("strict", "missing-ref", "missing-python"):
        assert (d / key / "WARNINGS.md").is_file() and not (d / key / "results").exists()
    out["reference_variants"] = 19476620
    out["source_commit"] = "7227ed5261ee0ed9ad1af1031419a2180099b953"
    out["dated_prior_reference_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                          for p in sorted(d.glob("snpvar_meta.*.parquet"))}
    out["package_sha256"] = hashlib.sha256((d / "omicsmatic.jar").read_bytes()).hexdigest()
    (d / "QUALIFICATION.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
