"""Emit technical comparison status without exporting study measurements or group fractions."""

import argparse
import json
from pathlib import Path

EXPECTED = {"a": 171, "b": 78, "c": 171, "d": 78}
MODES = ["table-high", "numeric-strict", "numeric-inclusive"]


def verify(figure, comparison):
    if (
        set(figure) != set(EXPECTED)
        or [r["selection"] for r in comparison["results"]] != MODES
    ):
        raise ValueError("Figure or prespecified coverage selections are incomplete.")
    optical = sum(
        c["optical_numerator"] is not None
        for panel in figure.values()
        for c in panel["figure_cells"].values()
    )
    if optical != 428:
        raise ValueError(
            "Independent figure readback differs from the qualified OCR environment."
        )
    for mode in comparison["results"]:
        for name, n in EXPECTED.items():
            row = mode["panels"][name]
            cells = list(row["cells"].values())
            if (
                len(cells) != n
                or row["members_outside_axis_labels"]
                or row["pairs_outside_axis_labels"]
                or any(
                    c["numerator_agrees"] is not True
                    or c["denominator_agrees"] is not True
                    for c in cells
                )
            ):
                raise ValueError(
                    "A published numerator, denominator or group differs. Inspect the private comparison."
                )
    checks = comparison["workbook_checks"]
    if any(
        checks[k]
        for k in (
            "table_batch_differs_from_strict_numeric_high",
            "table_batch_differs_from_inclusive_numeric_high",
            "threshold_counts_nonmonotone",
            "threshold_totals_nonmonotone",
            "same_threshold_count_maximum_disagreement",
        )
    ):
        raise ValueError("At least one published batch or threshold check differs.")
    return dict(
        study="P071",
        doi="10.1038/s41586-025-09799-x",
        comparison="Original Table S12 against Extended Data Fig. 4",
        source_figure_pdf_page=18,
        panel_labels={
            "a": "site and status, >8 cM",
            "b": "site, >8 cM",
            "c": "site and status, >12 cM",
            "d": "site, >12 cM",
        },
        distinct_symmetric_cells=EXPECTED,
        unique_cell_checks=sum(EXPECTED.values()),
        optical_cells=optical,
        independent_visual_cells=sum(EXPECTED.values()) - optical,
        checks=[
            "Every printed numerator matches a count of distinct S12 pairs with positive n_IBD at the panel cutoff.",
            "Every printed denominator matches the number of possible distinct pairs formed from the group membership reconstructed from S12.",
            "The author high-coverage flag and both explicit numerical coverage boundary conventions agree in this table.",
            "Counts and total lengths in the four S12 threshold bins are monotonic. Each positive count is consistent with the printed per-pair maximum.",
        ],
        scope="Published summary and figure comparison. Individual segments, haplotype posteriors and calling thresholds cannot be recovered from S12.",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("figure", "comparison", "output"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    result = verify(
        json.loads(args.figure.read_bytes()), json.loads(args.comparison.read_bytes())
    )
    with args.output.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
