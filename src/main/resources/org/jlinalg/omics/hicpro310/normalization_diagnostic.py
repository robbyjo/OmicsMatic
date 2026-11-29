"""Replay complete original iced 0.5.10 API calls, exposing its unmodified convergence log.

No source patches, cell selection, threshold changes, bias repair or hidden refit parameters.
Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""
import json
import re
import sys
from pathlib import Path
import numpy as np
from scipy import sparse
import iced
from iced.io import load_counts, write_counts


class OriginalLog:
    def __init__(self, original):
        self.original = original
        self.pending = ""
        self.breaks = []
        self.last_iteration = None
        self.last_change = None

    def write(self, text):
        self.original.write(text)
        self.pending += text
        while "\n" in self.pending:
            line, self.pending = self.pending.split("\n", 1)
            match = re.fullmatch(r"break at iteration ([0-9]+)", line)
            if match:
                self.breaks.append(int(match.group(1)))
            match = re.fullmatch(r"ICE at iteration ([0-9]+) (.+)", line)
            if match:
                self.last_iteration = int(match.group(1))
                self.last_change = match.group(2)
        if len(self.pending) > 1048576:
            raise RuntimeError("Original ICE diagnostic line exceeds capacity")
        return len(text)

    def flush(self):
        self.original.flush()


def main():
    if len(sys.argv) != 8 or iced.__version__ != "0.5.10":
        raise RuntimeError("Exact original iced 0.5.10 and seven complete explicit arguments required")
    source, destination, report, low, high, iterations, epsilon = sys.argv[1:]
    counts = sparse.csr_matrix(load_counts(source, base=1))
    if float(low) != 0:
        counts = iced.filter.filter_low_counts(
            counts, percentage=float(low), remove_all_zeros_loci=True,
            copy=False, sparsity=False, verbose=False)
    if float(high) != 0:
        counts = iced.filter.filter_high_counts(counts, percentage=float(high), copy=False)
    log = OriginalLog(sys.stdout)
    original_stdout = sys.stdout
    try:
        sys.stdout = log
        counts, bias = iced.normalization.ICE_normalization(
            counts, max_iter=int(iterations), copy=False, verbose=2,
            eps=float(epsilon), output_bias=True)
    finally:
        sys.stdout = original_stdout
    if len(log.breaks) > 1:
        raise RuntimeError("Unexpected original ICE convergence diagnostic population")
    write_counts(destination, sparse.coo_matrix(counts), base=1)
    np.savetxt(destination + ".biases", bias)
    with Path(report).open("x", encoding="utf-8", newline="\n") as output:
        json.dump(dict(schema_version=1, original_iced_version=iced.__version__,
                       converged=len(log.breaks) == 1,
                       source_break_iteration=log.breaks[0] if log.breaks else None,
                       source_last_logged_iteration=log.last_iteration,
                       source_last_logged_bias_change=log.last_change,
                       max_iterations=iterations, epsilon=epsilon,
                       filter_low_count_fraction=low, filter_high_count_fraction=high,
                       base=1, remove_all_zeros_loci=True,
                       original_api_replay=True, independent_native_ICE_refit=False),
                  output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
