"""Compare the native pair summary to the verified original ancIBD 0.5 source on anonymous software controls."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile

import numpy as np
import pandas as pd

ARCHIVE = "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f"


def compare(args):
    if hashlib.sha256(args.archive.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("Require the original PyPI ancIBD 0.5 source distribution")
    with tarfile.open(args.archive) as original:
        raw = original.extractfile("ancIBD-0.5/ancIBD/IO/ind_ibd.py").read()
    namespace = {}
    exec(compile(raw, "ancIBD/IO/ind_ibd.py", "exec"), namespace)
    records = []
    # Include repeated rows, reverse pair orientations, crossed chromosomes and strict equality.
    for (i, j), (length, density, shift) in itertools.product(
        itertools.permutations("ABCDEF", 2),
        itertools.product([0.04, 0.06, 0.08, 0.10, 0.12, 0.16, 0.20, 0.31], [60, 220, 300], [-1, 0, 1])):
        ch = len(records) % 22 + 1
        records.append((i, j, ch, round(length * 100 * density) + shift, length))
    result = []
    with tempfile.TemporaryDirectory() as scratch:
        d = Path(scratch); segments = d / "segments.tsv.gz"
        pd.DataFrame(records, columns=["iid1", "iid2", "ch", "length", "lengthM"]).to_csv(segments, sep="\t", index=False)
        for i, (cutoffs, minimum, snps) in enumerate([([8,12,16,20],6,220),([20,8,16],4,60),([8.0,6],0,0),([8],100,0)]):
            direct = namespace["create_ind_ibd_df"](str(segments), min_cms=cutoffs, min_cm=minimum, snp_cm=snps, output=False)
            dest = d / f"native{i}.tsv"
            cmd = [str(args.java), "-jar", str(args.jar), "ancibd", "summarize", "--segments", str(segments),
                   "--min-cms", ",".join(map(str,cutoffs)), "--min-cm", str(minimum), "--snp-cm", str(snps), "--out", str(dest)]
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            native = pd.read_csv(dest, sep="\t")
            if list(native.columns) != list(direct.columns):
                raise ValueError("Column layout differs")
            if direct.shape != native.shape or list(zip(direct.iid1,direct.iid2)) != list(zip(native.iid1,native.iid2)):
                raise ValueError("Ordered pair axis differs")
            err = 0.0
            for col in direct.columns[2:]:
                a = direct[col].to_numpy(dtype=float); b = native[col].to_numpy(dtype=float)
                if len(a): err = max(err, float(np.max(np.abs(a-b))))
                if col.startswith("n_IBD>"): np.testing.assert_array_equal(a,b)
                else: np.testing.assert_allclose(a,b,rtol=1e-13,atol=1e-13)
            result.append(dict(thresholds_cm=cutoffs,filter_cm=minimum,filter_snps_per_cm=snps,
                               pairs=len(direct),columns=len(direct.columns),maximum_absolute_difference_cm=err))
    return dict(software_control="anonymous Cartesian product of length and density boundaries",source_archive_sha256=ARCHIVE,
                original_ind_ibd_py_sha256=hashlib.sha256(raw).hexdigest(),input_rows=len(records),numpy=np.__version__,
                pandas=pd.__version__,exact_ordered_pair_and_count_checks=True,comparisons=result)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["archive","jar","java","output"]: parser.add_argument("--"+key,required=True,type=Path)
    args=parser.parse_args()
    result = compare(args)
    with args.output.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
