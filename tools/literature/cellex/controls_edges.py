"""Exercise CELLEX sparse input, undefined original outputs, and failed/absent dependencies."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

from controls import KEYS, delta, digest


def run(bridge, work):
    import cellex
    import numpy as np
    import pandas as pd
    from scipy.io import mmwrite
    from scipy.sparse import coo_matrix
    work.mkdir(mode=0o700)
    d = np.array([[2,4,6,8,0,0],[0,2,2,4,4,6],[2,2,2,2,2,2],[0,0,0,0,0,0]],dtype=float)
    genes = pd.Index(["g1","g2","g3","g4"])
    cells = pd.Index(["c-1","c-2","c-3","c-4","c-5","c-6"])
    annotation = pd.Series(["Z","A","Z","A","Z","A"], index=cells)
    model = cellex.ESObject(pd.DataFrame(np.asfortranarray(d),index=genes,columns=cells),
                            annotation=annotation, dtype="float32", remove_non_expressed=False, normalize=False, anova=False)
    model.compute()
    row, col = np.nonzero(d)
    coo = coo_matrix((np.r_[d[row,col]/2, d[row,col]/2, 0], (np.r_[row,row,3],np.r_[col,col,0])),shape=d.shape)
    mmwrite(str(work/"counts.mtx"),coo,symmetry="general")
    pd.DataFrame({"gene_id":genes}).to_csv(work/"genes.tsv",sep="\t",index=False)
    pd.DataFrame({"cell_id":cells,"cell_type":annotation.to_numpy()}).to_csv(work/"cells.tsv",sep="\t",index=False)
    execute = [sys.executable, bridge, "--counts", work/"counts.mtx", "--genes", work/"genes.tsv",
               "--cells", work/"cells.tsv","--normalize","false","--anova","false","--remove-non-expressed","false"]
    good = subprocess.run([*execute, "--out",work/"good"],text=True,capture_output=True)
    if good.returncode:
        raise ValueError(good.stderr)
    undefined = 0
    total = 0
    for k in KEYS:
        p = work/"good"/(k+".tsv.gz")
        actual = pd.read_csv(p,index_col=0,sep="\t",float_precision="round_trip")
        with gzip.open(p,"rt") as raw:
            tokens = [token for line in raw for token in line.rstrip("\n").split("\t")[1:]]
        stats = delta(model.results[k],actual)
        if stats["different_finite"]:
            raise ValueError("Duplicate-coordinate summation mismatch in "+k)
        if sum(x in ("NaN","Inf","-Inf") for x in tokens) != stats["nonfinite"]:
            raise ValueError("Nonfinite token mismatch in "+k)
        undefined += stats["nonfinite"]
        total += stats["cells"]
    if undefined == 0 or "WARNING" not in good.stderr:
        raise ValueError("Missing upstream nonfinite result or diagnostic")
    (work/"duplicate.tsv").write_text("gene_id\ng1\ng1\ng3\ng4\n")
    (work/"short.tsv").write_text("gene_id\ng1\ng2\n")
    bad = coo.copy()
    bad.data[0] = -0.5
    mmwrite(str(work/"negative.mtx"),bad,symmetry="general")
    bad.data[0] = np.nan
    mmwrite(str(work/"nan.mtx"),bad,symmetry="general")
    errors = {}
    for name, opts, exit_code in (("negative",["--counts",work/"negative.mtx"],2),("nan",["--counts",work/"nan.mtx"],2),
            ("repeated_gene",["--genes",work/"duplicate.tsv"],2),("wrong_dimensions",["--genes",work/"short.tsv"],2),
            ("missing_file",["--counts",work/"absent.mtx"],3),("missing_package",[],3)):
        prefix = [sys.executable, "-S", *execute[1:]] if name == "missing_package" else execute
        target = work/("failed-"+name)
        outcome = subprocess.run([*prefix,*opts,"--out",target],capture_output=True,text=True)
        marker = "SKIP3" if exit_code == 3 else "FAIL2"
        if outcome.returncode != exit_code or target.exists() or marker not in outcome.stderr:
            raise ValueError(f"Unexpected diagnostic {name} {outcome.returncode}: {outcome.stderr}")
        errors[name] = {"exit_code":exit_code,"empty_publication":True,"action_in_stderr":True}
    record={"status":"passed","bridge_sha256":digest(bridge),"coding":"All numeric input and output cells compared",
            "coo_entries":int(coo.nnz),"nonzero_dense_entries":int(np.count_nonzero(d)),"result_cells":total,
            "original_nonfinite_cells_preserved":undefined,"nonfinite_warning_visible":True,"failure_controls":errors}
    (work/"ORIGINAL-EDGE-CONTROLS.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bridge",type=Path)
    parser.add_argument("new_directory",type=Path)
    args=parser.parse_args()
    run(args.bridge.resolve(),args.new_directory.resolve())
