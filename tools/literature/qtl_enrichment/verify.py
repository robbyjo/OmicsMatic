# SPDX-License-Identifier: GPL-3.0-or-later
"""Check P234 set membership against Zenodo and fit a separate synthetic annotation panel."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import zlib

import numpy as np
import pandas as pd
import scipy
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from control import audit, control

COMMIT = "60f0d295d11b58bdf4035b4bbf8493828d09dd7f"
PINS = {
    "susie.tar.gz": "e23ae0d00d52a046680d4285034d63b092ea3b42d48512dd1b8270c57613e8a1",
    "pair_colocalizations.tar.gz": "5509494b6de3a8e20ac4f31dbbb6949dfd6e2c945c47368dac58d855c1ee05d2",
    "workflow/scripts/utils.py": "41cf190a3cff1f2fe6ed0655785dbf4d1c12e7c556c930107e52232618cbf350",
    "workflow/supplemental_figures/figure_s12.ipynb": "0d6ec8209277d6fce567e266ee17861d1295232fb161f54f65da7b8bed981992",
    "workflow/supplemental_figures/figures/figure_s12.pdf": "c65888abb3aaefc32810ed743a276a46eb0e063705a6a9c8e6824627be9c1954",
}
LABELS = ["vep_multi_gene", "vep_single_gene", "vep_promoter", "enhancer", "tad", "ctcf", "splice", "nmd"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def reference(helper):
    # Evaluate only the reviewed statistical function after checking the complete source digest.
    source = helper.read_bytes()
    if hashlib.sha256(source).hexdigest() != PINS["workflow/scripts/utils.py"]:
        raise ValueError("Unexpected statistical helper")
    name = "calculate_enrichment_with_covariates"
    node, = [n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == name]
    scope = {"np": np, "pd": pd, "sm": sm}
    exec(compile(ast.Module([node], type_ignores=[]), str(helper), "exec"), scope)
    return scope[name]


def figure(pdf):
    """Digitized targets only, separate from the synthetic regression checks."""
    streams = []
    raw = pdf.read_bytes()
    for match in re.finditer(rb"\bstream\r?\n", raw):
        try:
            stream = zlib.decompress(raw[match.end():]).decode("latin-1")
        except zlib.error:
            continue
        if stream.count("BT") == 97:
            streams.append(stream)
    section, = streams
    section = section[44600:54500]
    lines = re.findall(r"1 j 1\.5 w 0 G\n([\d.]+) ([\d.]+) m\n([\d.]+) \2 l", section)
    points = re.findall(r"0\.5 w 1 G 0 g\n\n([\d.]+) [\d.]+ m", section)
    if len(lines) != 7 or len(points) != 7:
        raise ValueError((lines, points))
    targets = {}
    for name, (lo, _, hi), x in zip(LABELS[:7], lines, points, strict=True):
        # The ticks at 1 and 2 provide the affine coordinate calibration.
        odds, lower, upper = [1 + (float(v) - 418.864905) / 161.837637 for v in (x, lo, hi)]
        if not lower < odds < upper or abs(odds**2 - lower*upper) > 2e-8:
            raise ValueError(name)
        targets[name] = [round(v, 6) for v in (odds, lower, upper)]
    return targets


def compare(expected, actual, keys, columns):
    left = expected.set_index(keys, verify_integrity=True).sort_index()
    right = actual.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(left.index, right.index)
    errors = {}
    for column in columns:
        x = left[column].to_numpy(dtype=float)
        y = right[column].to_numpy(dtype=float)
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError(f"Invalid comparison for {column}")
        np.testing.assert_allclose(x, y, rtol=0, atol=1e-9, err_msg=column)
        errors[column] = float(np.max(np.abs(x-y)))
    return errors


def compare_panel(susie, target, fit, audited, calculate):
    # Recompute weights and gene matching from the panel and deposited PIPs, independently of Java.
    with tarfile.open(susie) as archive:
        original = pd.read_table(archive.extractfile("susie/Whole_Blood.susie.txt"), float_precision="round_trip")
    joined = pd.read_table(target).merge(original, on=["phenotype_id", "cs_id", "variant_id"],
                                         how="left", validate="many_to_one")
    key = "cs_phenotype_id"
    joined[key] = joined.phenotype_id + "_cs_" + joined.cs_id.astype(str)
    if not joined.pip.notna().all():
        raise ValueError("Unmatched test panel")
    matched = [" ".join({r.split("|")[1] for r in info.split(",") if gene.split(".")[0] in r})
               for gene, info in zip(joined.egene_id, joined.vep_info)]
    terms = pd.Series(matched)
    weighted = dict(any_effect=terms.ne(""), splice=terms.str.contains("splice"),
                    nmd=terms.str.contains("stop_gained"), tad=joined.qtl_in_tad,
                    ctcf=joined.vep_info.str.contains("CTCF_binding_site"),
                    enhancer=joined.vep_info.str.contains("enhancer"),
                    promoter=joined.vep_info.str.contains("promoter"), signed_afc=joined.log2_aFC)
    for name, values in weighted.items():
        joined[name] = values * joined.pip
    totals = joined.groupby([key, "egene_id"])[[*weighted, "pip"]].sum()
    genes = totals[list(weighted)].div(totals.pip, axis=0)
    genes["abs_afc"] = genes.signed_afc.abs()
    genes["pip_sum"] = totals.pip
    genes = genes.reset_index()
    errors = {"gene_effects": compare(genes, pd.read_table(fit / "gene-effects.tsv"), [key, "egene_id"],
                                       [*weighted, "abs_afc", "pip_sum"])}
    groups = genes.groupby(key)
    effects = groups.abs_afc.agg(["mean", "std", "size"])
    sets = groups[["promoter", "enhancer", "ctcf", "tad", "splice", "nmd"]].max()
    sets = sets.rename(columns={"promoter": "vep_promoter"})
    hits = genes.any_effect.gt(0).groupby(genes[key]).sum()
    sets["vep_multi_gene"] = hits.gt(1).astype(float)
    sets["vep_single_gene"] = hits.eq(1).astype(float)
    sets["num_genes"] = effects["size"]
    sets["cv_afc"] = effects["std"] / effects["mean"] * 100
    membership = pd.read_table(audited)
    members = membership[membership.tissue == "Whole_Blood"][[key, "signal_id"]]
    sets = sets.reset_index().merge(members, how="left", validate="one_to_one")
    sets["signal_cv"] = sets.groupby("signal_id").cv_afc.transform("mean")
    sets["median_cv"] = sets.signal_cv.median()
    high = sets.signal_cv > sets.median_cv
    sets["high"] = high.astype(int)
    actual = pd.read_table(fit / "observations.tsv")
    errors["observations"] = compare(sets, actual, [key, "signal_id"],
                                     [*LABELS, "num_genes", "cv_afc", "signal_cv", "median_cv", "high"])
    result = calculate(sets[high], sets[~high], LABELS, covar_cols=["num_genes"])
    estimate = pd.read_table(fit / "enrichment.tsv")
    if not result.reason.eq("success").all() or len(result) != 8:
        raise ValueError(result)
    errors["estimates"] = compare(result, estimate, ["annotation", "reason"],
                                  ["odds_ratio", "ci_lower", "ci_upper", "p_value"])
    for label in LABELS:
        row = estimate.set_index("annotation").loc[label]
        for group, selected in [("high", high), ("low", ~high)]:
            x = sets.loc[selected, label]
            if (row[group], row[group+"_pos"], row[group+"_neg"]) != (len(x), x.eq(1).sum(), x.eq(0).sum()):
                raise ValueError(f"Incorrect screening counts for {label}")
    return dict(genes=len(genes), observations=len(sets), high=int(high.sum()), low=int((~high).sum()),
                models=len(result), max_absolute_error=errors,
                synthetic_estimates=estimate.to_dict(orient="records"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    inputs, out = args.inputs, args.out
    for name, pin in PINS.items():
        if digest(inputs / name) != pin:
            raise ValueError(f"Unexpected input. Restore {name} using the pinned study version")
    out.mkdir(parents=True, exist_ok=False)
    susie = inputs / "susie.tar.gz"
    pairs = inputs / "pair_colocalizations.tar.gz"
    command = [args.java, "-Xmx3g", "-jar", args.jar, "vep-tools", "qtl-enrichment", "--no-config",
               "--no-log", "--susie", susie, "--pairs", pairs]
    subprocess.run([*command, "--mode", "audit", "--out", out / "audit"], check=True)
    table = out / "audit" / "credible-sets.tsv"
    counts = audit(susie, pairs, table)
    counts["pip_mass_above_one"] = int(pd.read_table(table).pip_sum.gt(1 + 1e-12).sum())
    panel = out / "synthetic.tsv"
    synthetic = control(susie, panel)
    fit = out / "fit"
    subprocess.run([*command, "--mode", "fit", "--tissue", "Whole_Blood",
                    "--annotations", panel, "--out", fit], check=True)
    synthetic.update(compare_panel(susie, panel, fit, table, reference(inputs / "workflow/scripts/utils.py")))
    report = dict(commit=COMMIT, inputs=PINS, audit=counts, synthetic=synthetic,
                  digitized_odds_and_intervals=figure(inputs / "workflow/supplemental_figures/figures/figure_s12.pdf"),
                  versions=dict(python=sys.version.split()[0], pandas=pd.__version__, numpy=np.__version__,
                                scipy=scipy.__version__, statsmodels=sm.__version__),
                  outputs={p.relative_to(out).as_posix(): digest(p) for p in sorted(out.rglob("*.tsv"))})
    (out / "comparison.json").write_text(json.dumps(report, allow_nan=False, indent=2) + "\n", encoding="utf8")
    print(f"Verified {counts['sets']} public credible sets and {synthetic['models']} synthetic models")


if __name__ == "__main__":
    main()
