"""Compare the packaged MAJIQ workflow with direct runs and the public LaDDR intron extractor."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path, sep="\t", comment="#")


def compare():
    official = read("public-serial/calls.tsv")
    batched = read("public-serial-batch10/psi.tsv")
    packaged = read("final-package/results/psi.tsv")
    assert official.shape == batched.shape == packaged.shape == (347, 149)
    assert list(official) == list(batched) == list(packaged)
    pd.testing.assert_frame_equal(batched,packaged,check_exact=True)
    for frame in (batched, packaged):
        pd.testing.assert_frame_equal(official.iloc[:, :16], frame.iloc[:, :16], check_exact=True)
    raw = {}
    estimates = {}
    for field in ("raw_coverage", "raw_psi_mean", "raw_psi_std", "bootstrap_psi_std",
                  "psi_quantile_0.025", "psi_quantile_0.500", "psi_quantile_0.975"):
        cols = [c for c in official if c.endswith(" "+field)]
        assert len(cols) == 19
        x, y = official[cols], packaged[cols]
        assert x.isna().equals(y.isna()) and x.isna().equals(batched[cols].isna())
        delta = (x-y).abs()
        diff = int((delta.fillna(0) != 0).sum().sum())
        if field.startswith("raw_"):
            pd.testing.assert_frame_equal(x, y, check_exact=True)
            pd.testing.assert_frame_equal(x, batched[cols], check_exact=True)
            raw[field] = dict(compared=int(x.notna().sum().sum()), missing=int(x.isna().sum().sum()), different=diff)
        else:
            finite = delta.to_numpy()[np.isfinite(delta.to_numpy())]
            estimates[field] = dict(different=diff, compared=int(finite.size), maximum_absolute=float(finite.max()))
    for a,b in [("oracle-final.tsv","final-package/results/retained-introns.tsv"),
                ("oracle-small.tsv","final-native/results/retained-introns.tsv")]:
        pd.testing.assert_frame_equal(read(a),read(b),check_exact=True)
    introns = read("oracle-final.tsv")
    assert introns.shape == (60,35)
    assert read("oracle-small.tsv").shape == (4,22)
    per_run = {}
    for filename in ("public-direct/calls.tsv","public-direct-batch10/psi.tsv","public-package/results/psi.tsv"):
        tab = read(filename)
        counts = tab[[c for c in tab if c.endswith(" raw_psi_mean")]].count()
        per_run[filename] = dict(finite=int(counts.sum()), entirely_missing_samples=int((counts==0).sum()))
    with Path("omicsmatic-0.4.1.jar").open("rb") as stream:
        jar = hashlib.file_digest(stream,"sha256").hexdigest()
    same_build_one=read("public-serial-same-build-one-batch/psi.tsv")
    return dict(packaged_jar_sha256=jar, experiments=19, event_rows=347, output_columns=149, raw=raw,
                equal_same_layout_cells=int(packaged.size),
                independent_builds_same_single_batch_equal=official.equals(same_build_one),
                same_build_different_batch_layout_equal=batched.equals(same_build_one),
                bootstrap_and_quantiles=estimates, missing_masks_equal=True, annotated_fields_equal=16,
                native_public=dict(retained_introns=60,columns=35,sample_columns=19,author_table_equal=True),
                native_SRSF4=dict(retained_introns=4,columns=22,sample_columns=6,author_table_equal=True),
                multithreaded_upstream_diagnostics=per_run)


if __name__ == "__main__":
    print(json.dumps(compare(),indent=2))
