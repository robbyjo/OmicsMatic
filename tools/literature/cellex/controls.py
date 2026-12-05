"""Qualify CELLEX against the mouse brain control from the upstream 1.2.2 release.

Invoke prepare with the release archive and a new private reference directory.
Invoke compare with that directory, the checked-in or extracted Python bridge, and a new output directory.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

TAG = "5b41b0505c734da42dc1b694b4f8aa46712ac9a8"
ARCHIVE_SHA = "6a504f394119cc295b351e6f199b758938c58223e9d2b62b3a418ffb79f7e012"
PREFIX = "CELLEX-" + TAG + "/tests/_benchmark/"
METRICS = ("det", "ep", "ges", "nsi")
KEYS = [f"{m}.{s}" for m in METRICS for s in ("esw", "esw_null", "pvals", "esw_s")] + ["esmu", "essd"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def delta(a, b):
    import numpy as np
    if not a.index.equals(b.index) or not a.columns.equals(b.columns):
        raise ValueError("The gene or cell type labels or their order differ")
    x, y = a.to_numpy(dtype=np.float64), b.to_numpy(dtype=np.float64)
    equal_classes = (np.array_equal(np.isnan(x), np.isnan(y)) and
                     np.array_equal(np.isposinf(x), np.isposinf(y)) and
                     np.array_equal(np.isneginf(x), np.isneginf(y)))
    if not equal_classes:
        raise ValueError("The original and compared tables differ in nonfinite classes")
    good = np.isfinite(x)
    return {"cells": int(x.size), "nonfinite": int((~good).sum()), "different_finite": int((x[good] != y[good]).sum()),
            "maximum_absolute_error": float(np.max(np.abs(x[good]-y[good]), initial=0))}


def direct(home, model):
    """Serialize original values independently via csv + repr(float); also export upstream summaries."""
    import pandas as pd
    import numpy as np
    summary = model.summary_data
    def emit(path, frame, first):
        with gzip.open(path, "wt", newline="", encoding="utf-8") as stream:
            out = csv.writer(stream, delimiter="\t", lineterminator="\n")
            out.writerow([first, *frame.columns])
            for idx, row in zip(frame.index, frame.to_numpy()):
                out.writerow([idx, *(repr(float(x)) for x in row)])
    for key in KEYS:
        emit(home / (key + ".tsv.gz"), model.results[key], "gene_id")
    detail = home / "summary"
    detail.mkdir()
    for key in ("mean","mean_null","n_nonzero","n_nonzero_null","variance","variance_null"):
        emit(detail / (key + ".tsv.gz"), getattr(summary,key), "gene_id")
    for key in ("n_cells_per_anno","n_cells_per_anno_null"):
        value = getattr(summary,key)
        emit(detail / (key + ".tsv.gz"), value.to_frame("count"), "cell_type")
    for key, value, field in (("overall_mean", np.mean(summary.data.values,axis=1), "mean"),
                              ("overall_nonzero", np.count_nonzero(summary.data.values,axis=1), "nonzero")):
        emit(detail / (key + ".tsv.gz"), pd.DataFrame({field:value},index=summary.data.index), "gene_id")


def prepare(archive, output):
    import cellex
    import numpy as np
    import pandas as pd
    from scipy.io import mmwrite
    from scipy.sparse import coo_matrix
    if digest(archive) != ARCHIVE_SHA:
        raise ValueError("Supply exact CELLEX v1.2.2 tag archive " + ARCHIVE_SHA)
    output.mkdir(mode=0o700)
    with tarfile.open(archive) as release:
        def original_table(name):
            with release.extractfile(PREFIX+name) as archived, gzip.GzipFile(fileobj=archived) as stream:
                return pd.read_csv(stream, index_col=0)
        data = original_table("zeisel2018_mousebrain_subset_data.csv.gz")
        metadata = original_table("zeisel2018_mousebrain_subset_metadata.csv.gz")
        if not data.columns.equals(metadata.index):
            raise ValueError("Author expression and annotation axes differ")
        genes = pd.DataFrame({"gene_id":data.index})
        cells = pd.DataFrame({"cell_id":metadata.index, "cell_type":metadata.iloc[:,0].to_numpy()})
        genes.to_csv(output/"genes.tsv",index=False,sep="\t")
        cells.to_csv(output/"cells.tsv",index=False,sep="\t")
        with gzip.open(output/"counts.mtx.gz","wb") as handle:
            mmwrite(handle, coo_matrix(data.values), field="real",precision=17,symmetry="general")
        baseline = {}
        layouts = {}
        for dtype in ("float32","float64"):
            dest = output/dtype
            dest.mkdir()
            model = cellex.ESObject(data=data.copy(), annotation=metadata.copy(), dtype=dtype)
            model.compute()
            if set(model.results) != set(KEYS):
                raise ValueError("Original did not generate the complete 18 result tables")
            direct(dest, model)
            layouts[dtype] = {}
            for key in ("data","mean","mean_null","variance","n_nonzero"):
                a = getattr(model.summary_data,key).to_numpy()
                layouts[dtype][key] = {"dtype":str(a.dtype), "shape":list(a.shape), "strides":list(a.strides),
                                      "F_contiguous":bool(a.flags.f_contiguous)}
            if dtype == "float64":
                for key in KEYS:
                    result = model.results[key]
                    frozen = original_table("mousebrain_subset."+key+".csv.gz")
                    baseline[key] = delta(result, frozen)
                    different = ~np.isclose(result.values, frozen.values, rtol=1e-10, atol=1e-12,
                                             equal_nan=True)
                    baseline[key]["outside_rtol1e_10_atol1e_12"] = int(different.sum())
                    if key in ("ges.esw", "ges.esw_null"):
                        summary = model.summary_data
                        nonzero = summary.n_nonzero if key == "ges.esw" else summary.n_nonzero_null
                        all_inside = (nonzero.values == np.count_nonzero(summary.data.values, axis=1)[:, None])
                        baseline[key]["outside_tolerance_with_zero_expressing_cells_in_other_types"] = int(
                            np.count_nonzero(different & all_inside))
    record = {"upstream_commit":TAG,"archive_sha256":ARCHIVE_SHA,"input_genes":len(genes),"input_cells":len(cells),
              "annotated_types":int(cells.cell_type.nunique()),"layouts":layouts,"released_float64_comparison":baseline}
    (output/"direct.json").write_text(json.dumps(record,indent=2)+"\n")


def compare(reference, bridge, output):
    from importlib import metadata
    import numpy as np
    import pandas as pd
    output.mkdir(mode=0o700)
    record = json.loads((reference/"direct.json").read_text())
    comparisons, summaries = {}, {}
    for dtype in ("float32","float64"):
        out = output/dtype
        base = [sys.executable,bridge,"--counts",reference/"counts.mtx.gz","--cells",reference/"cells.tsv",
                "--genes",reference/"genes.tsv","--dtype",dtype]
        with (output / (dtype+".log")).open("x") as log:
            subprocess.run([*base,"--out",out],stdout=log,stderr=subprocess.STDOUT,check=True)
        def read(path):
            return pd.read_csv(path,sep="\t",index_col=0,float_precision="round_trip")
        comparison = {}
        for key in KEYS:
            a = read(reference/dtype/(key+".tsv.gz"))
            b = read(out/(key+".tsv.gz"))
            comparison[key] = delta(a,b)
            if comparison[key]["different_finite"]:
                raise ValueError("Different direct CELLEX values in " + dtype + " " + key)
        comparisons[dtype] = comparison
        summary = output/(dtype+"-summary")
        with (output/(dtype+"-summary.log")).open("x") as log:
            subprocess.run([*base,"--out",summary,"--summaries-only","true"],stdout=log,stderr=subprocess.STDOUT,check=True)
        independent = reference/dtype/"summary"
        paths = sorted(independent.glob("*.tsv.gz"))
        if len(paths) != 10 or {x.name for x in paths} != {x.name for x in summary.glob("*.tsv.gz")}:
            raise ValueError("Summary-only output names differ from original metric inputs")
        summaries[dtype] = {x.name:delta(read(x),read(summary/x.name)) for x in paths}
        if any(s["different_finite"] for s in summaries[dtype].values()):
            raise ValueError("Summary-only payload differs from the original summaries")
    record.update(status="passed",wheel_sha256="d3f7d920c038e547b07e25e524e64f14541178a5699b5da43f6cd76d253bf3da",
                  source="https://github.com/perslab/CELLEX/tree/"+TAG+"/tests",bridge_sha256=digest(bridge),
                  replay_sha256=digest(Path(__file__)),package_versions={name:metadata.version(name) for name in
                  ("cellex","numpy","scipy","pandas","h5py","plotnine","loompy")},python=sys.version.split()[0],
                  direct_vs_bridge=comparisons, direct_vs_summary_export=summaries,
                  scope="Released 27,998-gene, 1,099-cell mouse-brain control with default preprocessing and all four specificity metrics; upstream frozen reference uses float64.")
    (output/"ORIGINAL-CONTROLS.json").write_text(json.dumps(record,indent=2)+"\n")
    print("Compared",sum(x["cells"] for tabs in comparisons.values() for x in tabs.values()),"values")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("release_archive",type=Path)
    prep.add_argument("new_reference_directory",type=Path)
    compare_parser = sub.add_parser("compare")
    compare_parser.add_argument("reference_directory",type=Path)
    compare_parser.add_argument("bridge",type=Path)
    compare_parser.add_argument("new_results_directory",type=Path)
    opts = p.parse_args()
    if opts.action == "prepare":
        prepare(opts.release_archive,opts.new_reference_directory)
    else:
        compare(opts.reference_directory,opts.bridge,opts.new_results_directory)
