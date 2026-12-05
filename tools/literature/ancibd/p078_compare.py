"""Compare original and native ancIBD pair summaries and both published Figure 3a data sources."""
import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd


KEY = ["iid1", "iid2"]
THRESHOLDS = [8, 12, 16, 20]
COUNTS = [f"n_IBD>{x}" for x in THRESHOLDS]
LENGTHS = ["max_IBD"] + [f"sum_IBD>{x}" for x in THRESHOLDS]
COLUMNS = KEY + ["max_IBD"] + [k for x in THRESHOLDS for k in (f"sum_IBD>{x}", f"n_IBD>{x}")]


def read_table(path):
    table = pd.read_csv(path, sep="\t", dtype={"iid1": str, "iid2": str}, float_precision="round_trip")
    if list(table.columns) != COLUMNS or table[COLUMNS].isna().any().any() or table.duplicated(KEY).any():
        raise ValueError("Output column layout, missing values or pair identities differ")
    return table.set_index(KEY)


def published(inputs):
    joint = inputs / "41588_2023_1582_MOESM4_ESM.xlsx"
    figure = inputs / "41588_2023_1582_MOESM6_ESM.xlsx"
    def first_columns(path, sheet, header):
        return pd.read_excel(path, sheet_name=sheet, header=header, usecols=range(len(COLUMNS)),
                             dtype={"iid1": str, "iid2": str}).set_index(KEY)
    summary = first_columns(joint, "Table2_Results.IBD_Published", 1)
    plotted = first_columns(figure, "Table1_3a", 0)
    if not summary.equals(plotted) or summary.index.has_duplicates or summary.empty:
        raise ValueError("Supplementary Table 2 and Figure 3a have different source data")
    manifest = pd.read_excel(joint, sheet_name=0, header=1, usecols=["iid", "Master ID"], dtype=str)
    return summary, manifest


def compare(inputs, original_file, native_file):
    original = read_table(original_file)
    native = read_table(native_file)
    if not original.index.equals(native.index):
        raise ValueError("Ordered source pair keys or output order differ")
    if not np.array_equal(original[COUNTS].to_numpy(), native[COUNTS].to_numpy()):
        raise ValueError("One or more segment counts differs from the original")
    errors = (original[LENGTHS] - native[LENGTHS]).abs().max()
    if not np.allclose(original[LENGTHS], native[LENGTHS], atol=5e-11, rtol=4e-14):
        raise ValueError("One or more segment lengths differs from the original")
    pub, metadata = published(inputs)
    missing = pub.index.difference(native.index)
    if len(missing):
        raise ValueError("A published ordered pair is missing from the native summary")
    matched = native.loc[pub.index]
    lengths = {}
    for col in LENGTHS:
        diff = (matched[col] - pub[col]).abs()
        lengths[col] = dict(maximum_absolute_difference=float(diff.max()),
                            within_half_millionth_cm=int((diff <= 0.5e-6).sum()),
                            equal_at_ten_significant_digits=int(sum(float(format(x, ".10g")) == y
                                for x, y in zip(matched[col], pub[col]))))
    counts = {col:int((matched[col] == pub[col]).sum()) for col in COUNTS}
    eligible = native[native["n_IBD>12"] > 0]
    extra = eligible.loc[~eligible.index.isin(pub.index)]
    enrolled = set(metadata["iid"])
    if (pub["n_IBD>12"] <= 0).any():
        raise ValueError("A published pair lies outside the plotted threshold")
    return dict(study="P078", doi="10.1038/s41588-023-01582-w", segment_release="10.5281/zenodo.8417049",
                original_and_native=dict(ordered_pairs=len(native), identical_integer_counts=len(native)*len(COUNTS),
                    compared_numeric_lengths=len(native)*len(LENGTHS), maximum_length_differences_cm=errors.to_dict(),
                    absolute_tolerance_cm=5e-11, relative_tolerance=4e-14),
                published_comparison=dict(table2_equal_figure3a=True, study_individuals=len(enrolled),
                    published_pairs=len(pub), absent_published_pairs=len(missing), matched_counts=counts,
                    length_comparisons=lengths, all_output_pairs_above_12_cm=len(eligible),
                    additional_ordered_pairs=len(extra), extra_pairs_with_both_ids_in_study_metadata=int(sum(
                        a in enrolled and b in enrolled for a,b in extra.index)),
                    additional_pairs_total_cm_range=(None if extra.empty else
                        [float(extra["sum_IBD>12"].min()), float(extra["sum_IBD>12"].max())])),
                interpretive_limit="The Figure 3 notebook includes study, individual and relatedness-coefficient filters. "
                                   "The segment file alone does not establish which author filter excluded each additional pair.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("originals", "original_summary", "native_summary", "out"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    q = compare(args.originals, args.original_summary, args.native_summary)
    args.out.write_text(json.dumps(q, indent=2) + "\n", encoding="utf-8")
