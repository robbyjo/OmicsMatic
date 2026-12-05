"""Build independent original CELLEX tables from the original CSV with log normalization disabled."""
import argparse
import gzip
from pathlib import Path
import tarfile

import cellex
import pandas as pd
from controls import ARCHIVE_SHA, PREFIX, digest, direct


def run(archive, out):
    if digest(archive) != ARCHIVE_SHA:
        raise ValueError("Use the pinned author archive")
    out.mkdir(mode=0o700)
    with tarfile.open(archive) as t:
        def read(kind):
            path = PREFIX + "zeisel2018_mousebrain_subset_" + kind + ".csv.gz"
            with t.extractfile(path) as src, gzip.GzipFile(fileobj=src) as handle:
                return pd.read_csv(handle,index_col=0)
        data, meta = read("data"), read("metadata")
    for dtype in ("float32","float64"):
        location = out/dtype
        location.mkdir()
        model = cellex.ESObject(data=data.copy(), annotation=meta.copy(), dtype=dtype, normalize=False)
        model.compute()
        direct(location,model)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("new_dir",type=Path)
    args=p.parse_args()
    run(args.archive,args.new_dir)
