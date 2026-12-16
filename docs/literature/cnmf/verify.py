"""Compare a packaged cNMF command with version 1.3.4 and the two R046 public program tables."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import zipfile

if not __debug__:
    raise RuntimeError("Do not disable assertions")
parser = argparse.ArgumentParser(description=__doc__)
for name in ("java", "jar", "work", "receipt", "archives"):
    parser.add_argument("--" + name, required=True, type=lambda x: Path(x).resolve())
a = parser.parse_args()
a.work.mkdir(parents=True)
assert not a.receipt.exists()
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(a.work/"mpl"), NUMBA_CACHE_DIR=str(a.work/"cache"))
import numpy as np
import pandas as pd


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(tag, *params, expected=0):
    dest = a.work / tag
    r = subprocess.run([a.java, "-Xmx1400m", "-jar", a.jar, "cnmf", *params, "--out", dest,
                        "--no-config", "--no-log"], capture_output=True, cwd=a.work, timeout=600)
    assert r.returncode == expected, (tag, r.stderr[-1250:])
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
    if expected:
        assert (b"FAIL2" if expected == 2 else b"SKIP3") in r.stderr
        assert (dest / "WARNINGS.md").is_file() and not list(dest.glob("*.tsv"))
    return dest


def table(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def published(case, k, checksum):
    p = a.archives / (case + ".zip")
    assert sha(p) == checksum
    names = {s: case + f"/cNMF_k{k}_{s}.csv" for s in ("usage", "spectra", "top_genes")}
    dest = a.work / case
    dest.mkdir()
    with zipfile.ZipFile(p) as z:
        for key, filename in names.items():
            (dest / (key + ".csv")).write_bytes(z.read(filename))
    scores = dest / "spectra.csv"
    usage = dest / "usage.csv"
    result = run("result-" + case, "report", "--layout", "pangi", "--spectra", scores, "--usage", usage)
    ref_top = pd.read_csv(dest / "top_genes.csv", keep_default_na=False).to_numpy().T
    ours = table(result / "top-genes.tsv").gene.to_numpy().reshape(k, 100)
    assert ref_top.shape == ours.shape
    blank = table(result / "unscored.tsv")
    raw = pd.read_csv(scores,index_col=0,keep_default_na=False,na_values=[""])
    assert len(blank) == (383 if k == 44 else 44)
    assert list(blank.gene) == list(raw.index[raw.isna().all(axis=1)])
    matches = int((ref_top == ours).sum())
    assert matches == k * 100, (matches,k)
    grouped = {}
    count = {}
    for chunk in pd.read_csv(usage, keep_default_na=False, chunksize=25000):
        x = chunk.iloc[:, 2:]
        scaled = x.div(x.sum(axis=1),axis=0)
        for label, rows in scaled.groupby(chunk["level_3_annot"]):
            grouped[label] = grouped.get(label, 0) + rows.sum(axis=0).values
            count[label] = count.get(label, 0) + len(rows)
    means = table(result / "mean-usage.tsv")
    assert set(means.group) == set(count)
    for label, rows in means.groupby("group"):
        assert all(rows.cells == count[label])
        np.testing.assert_allclose(rows.mean_fraction, grouped[label] / count[label], rtol=1e-11, atol=1e-13)
    return dict(archive_sha256=checksum, genes=len(raw),
                groups=len(count), cells=sum(count.values()), unscored=len(table(result / "unscored.tsv")),matched_top_genes=matches, means=len(means))
def fit():
    from cnmf.cnmf import cNMF, load_df_from_npz
    from importlib.metadata import version
    from unittest.mock import patch
    assert version("cnmf") == "1.3.4"
    rng = np.random.default_rng(906)
    n, g = 93, 48
    x = pd.DataFrame(rng.poisson(1.5+np.where(np.arange(n)[:, None]%3==np.arange(g)%3,24.,0)),
                     index=["c"+str(i) for i in range(n)], columns=["g"+str(i) for i in range(g)])
    x.index.name = "cell"
    path = a.work / "counts.tsv"
    x.astype(float).to_csv(a.work / "float.tsv", sep="\t")
    model = cNMF(output_dir=str(a.work), name="direct")
    # Independent fixed draws from RandomState, avoiding Windows C-long overflow in randint.
    seeds = np.random.RandomState(14).randint(1, 2**32-1, size=16, dtype=np.uint32)
    with patch.object(np.random, "randint", return_value=seeds.astype(np.int64)) as draw:
        model.prepare(str(a.work/"float.tsv"), components=[2,3], n_iter=8, seed=14, num_highvar_genes=30)
        draw.assert_called_once_with(low=1, high=2**32-1, size=16)
    model.factorize()
    model.combine()
    stats = [model.consensus(k, skip_density_and_return_after_stats=True, show_clustering=False).stats
             for k in [2,3]]
    model.consensus(3,density_threshold=.3,show_clustering=False)
    usage, scores, tpm, _ = model.load_results(3,.3)
    x.rename(index={"c0":"007","c1":"NA"},columns={"g0":"009","g1":"NA"}).to_csv(path,sep="\t")
    opts = ["fit","--counts",path,"--k","3","--grid","2:3:1","--genes","30","--replicates","8","--python"]
    dest = run("fit",*opts,sys.executable)
    assert list(table(dest/"usage.tsv").cell.iloc[:2]) == ["007","NA"]
    assert list(table(dest/"spectra.tsv").gene.iloc[:2]) == ["009","NA"]
    for f, mat in [("usage",usage),("spectra",scores),("tpm",tpm),
                   ("density",load_df_from_npz(model.paths["local_density_cache"]%3)),
                   ("consensus",load_df_from_npz(model.paths["consensus_stats"]%(3,"0_3")))]:
        actual = table(dest / (f+".tsv")).iloc[:,1:].to_numpy()
        np.testing.assert_allclose(actual,mat.to_numpy(),rtol=1e-9,atol=1e-9)
    np.testing.assert_allclose(table(dest / "grid.tsv").to_numpy(),
                               [[s.k,s.stability,s.prediction_error] for s in stats],rtol=1e-10)
    run("absent",*opts,a.work/"absent-python",expected=3)
    run("malformed","report","--spectra",path,"--usage",path,expected=2)
    return dict(provider=version("cnmf"),genes=g,cells=n,replicates=8,grid=[2,3],selected=3,
                hvg=30,missing_python=3,invalid_spectra=2,compared=["usage","spectra","tpm","density","consensus","grid"])


jar_hash = sha(a.jar)
result = fit()
atlas = [published("diseaseSI_k44",44,"ef5b31cd43e9d95789062dc06fad9b4c4ca864f5fee3cdab30b414ceaf3d478a"),
         published("healthyANDdisease_SI_LI_k64",64,"b57159c93c21b6964b2a34ad53788d5fecabe426732eede942d4017b55575fb5")]
print(atlas,flush=True)
assert sha(a.jar) == jar_hash
with a.receipt.open("x", encoding="utf8") as f:
    json.dump(dict(jar_sha256=jar_hash, synthetic_fit=result, released_results=atlas),f,indent=2)
    f.write("\n")
