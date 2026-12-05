"""Compare all original PBMC QC cells, inserted bases, tiles and doublet estimates with normal CLI results."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import zipfile

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def frame(path):
    return pd.read_csv(path, sep="\t", index_col="barcode", float_precision="round_trip").sort_index()


def axis(h):
    g = h["obs"]
    return list(g[g.attrs["_index"]].asstr()[:])


def csr(group):
    return sp.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=tuple(group.attrs["shape"]))


def sparse_comparison(reference, actual, matrix, selected_ids):
    with h5py.File(reference) as h1, h5py.File(actual) as h2:
        names1, names2 = axis(h1), axis(h2)
        if sorted(names2) != sorted(selected_ids):
            raise AssertionError("Filtered output barcode axis differs from the source predicate.")
        ix1 = {x:i for i,x in enumerate(names1)}
        ix2 = {x:i for i,x in enumerate(names2)}
        a = csr(h1[matrix])[[ix1[x] for x in selected_ids], :]
        b = csr(h2[matrix])[[ix2[x] for x in selected_ids], :]
        if a.shape != b.shape or (a != b).nnz:
            raise AssertionError("Source and packaged sparse positions or integer counts disagree.")
        return dict(rows=int(b.shape[0]), columns=int(b.shape[1]), nonzero=int(b.count_nonzero()), unequal_entries=0)


def run(args):
    jar = args.jar
    if jar and sha(jar) != args.jar_sha256:
        raise ValueError("Verify the qualifying executable digest.")
    env = dict(os.environ, OMP_NUM_THREADS="1", NUMBA_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", POLARS_MAX_THREADS="1")
    w = args.work
    bridge=w/"workflow.py"
    if jar:
        with zipfile.ZipFile(jar) as release:
            if release.read("org/jlinalg/omics/snapatac2/workflow.py") != bridge.read_bytes():
                raise ValueError("The checksum-verified JAR contains different bridge source.")
    spec=importlib.util.spec_from_file_location("snapatac2_qc_workflow",bridge)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    boundary=np.array([np.nan,-np.inf,np.nextafter(.5,0),.5,np.nextafter(.5,1),np.inf])
    doublet,singlet=module.threshold_decisions(boundary,.5)
    if doublet.tolist()!=[False,False,False,False,True,False] or singlet.tolist()!=[False,False,True,True,False,False]:
        raise AssertionError("Undefined, strict and inclusive doublet/singlet decisions changed.")
    dest = args.output
    dest.mkdir(parents=True, exist_ok=False)
    ctrl = w/"control"
    records = {}
    def invoke(name, version, operation, opts, empty=False):
        runner = args.runtime/version/"bin/python"
        out = dest/name
        cmd = (["java", "-XX:ActiveProcessorCount=1", "-Xmx512m", "-jar", str(jar), "snapatac2", operation,
                "--python", str(runner)] if jar else [str(runner), str(w/"workflow.py"), operation])
        cmd += ["--version", version] + list(map(str,opts)) + ["--out",str(out)]
        with (dest/(name+".log")).open("w") as log:
            pr = subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env)
        if pr.returncode != (2 if empty and jar else 0):
            raise RuntimeError(f"{name} exited {pr.returncode}; see its log.")
        result_dir = out/"results" if jar else out
        meta=json.loads((result_dir/"run.json").read_text())
        if meta["version"]!=version or meta["operation"]!=operation or (meta["status"]=="unreportable")!=empty:
            raise AssertionError("Unexpected status or release.")
        for file, expected in meta["outputs_sha256"].items():
            if sha(result_dir/file)!=expected:raise AssertionError("Output manifest mismatch.")
        return result_dir
    qcmixed=None
    for version in ("1.99.99.3","2.4.0"):
        d=w/("direct-"+version)
        original=frame(d/"qc-original.tsv")
        for case,n,c,rule in (("mixed",500,5,"both-pass"),("either",800,8,"either-pass"),
                              ("paper",1500 if version=="1.99.99.3" else 1000,2 if version=="1.99.99.3" else 10,"both-pass"),
                              ("empty",2000000,5,"both-pass")):
            flag_n=original.n_fragment>=n
            flag_t=original.tsse>=c
            pred=flag_n & flag_t if rule=="both-pass" else flag_n | flag_t
            key=version+"-"+case
            directory=invoke(key,version,"qc",["--fragments",ctrl/"fragments.tsv","--chrom-sizes",ctrl/"chrom.sizes",
                       "--annotation",ctrl/"genes.gff3","--min-fragments",n,"--min-tsse",c,"--qc-rule",rule],
                       empty=not pred.any())
            got=frame(directory/"qc.tsv")
            fields=["n_fragment","tsse","frac_dup","frac_mito"]
            if not got.index.equals(original.index) or not np.array_equal(got.keep,pred) or not np.array_equal(
                    got[fields].values,original[fields].values,equal_nan=True):
                raise AssertionError("QC barcode metrics or cutoff calls differ.")
            if case=="mixed" and not np.array_equal(got.keep,original.keep):
                raise AssertionError("Original filter_cells and packaged calls differ.")
            if version=="2.4.0" and case=="mixed":qcmixed=directory/"qc.h5ad"
            matrix="obsm/base_count" if version=="1.99.99.3" else "obsm/insertion"
            selected=list(original.index[pred])
            comparison=sparse_comparison(d/"raw.h5ad",directory/"qc.h5ad",matrix,selected)
            records[key]=dict(cells=len(got), kept=len(selected), cells_unequal=0, metric_values=len(got)*4,
                         finite_metric_values=int(np.isfinite(got[fields].values).sum()),
                         min_fragments=n,min_tsse=c,qc_rule=rule,insertion_matrix=comparison)
    direct=w/"direct-2.4.0"
    original=frame(direct/"doublets-original.tsv")
    for mode,cutoff in [("probability",.5),("score",.1)]:
        directory=invoke("doublets-"+mode,"2.4.0","doublets",["--input",qcmixed,"--blacklist",ctrl/"blacklist.bed",
                         "--threshold-mode",mode,"--threshold",cutoff])
        got=frame(directory/"doublets.tsv")
        fields=["doublet_score","doublet_probability"]
        if not got.index.equals(original.index) or not np.array_equal(got.called_doublet,original["called_"+mode]):
            raise AssertionError("Doublet prediction labels or threshold decisions differ.")
        delta=np.max(np.abs(got[fields].values-original[fields].values),axis=0)
        if not np.allclose(got[fields],original[fields],rtol=2e-10,atol=2e-12,equal_nan=True):
            raise AssertionError("Original doublet scores or probabilities differ.")
        comp=sparse_comparison(direct/"tiles.h5ad",directory/"doublets.h5ad","X",list(original.index))
        with h5py.File(direct/"tiles.h5ad") as a,h5py.File(directory/"doublets.h5ad") as b:
            for name in ("selected","count"):
                if not np.array_equal(a["var/"+name][:],b["var/"+name][:]):raise AssertionError("Feature selection mismatch.")
            fa,fb=a["var"],b["var"]
            if not np.array_equal(fa[fa.attrs["_index"]][:],fb[fb.attrs["_index"]][:]):raise AssertionError("Tile index mismatch.")
            selected_count=int(a["var/selected"][:].sum())
            values=original["doublet_"+mode]
            expected_singlets=[barcode for barcode in axis(b)
                               if np.isfinite(values.at[barcode]) and values.at[barcode] <= cutoff]
        saved=(directory/"singlets.tsv").read_text().splitlines()
        if saved!=["barcode"]+expected_singlets:
            raise AssertionError("Downstream singlet IDs or input order differ from original doublet decisions.")
        records["doublets-"+mode]=dict(cells=len(got),threshold=cutoff,mode=mode,
            called_doublets=int(got.called_doublet.sum()), unequal_calls=0, selected_features=selected_count,
            singlets=len(expected_singlets),original_ordered_singlet_ids_match=True,
            max_absolute_score_difference=float(delta[0]),max_absolute_probability_difference=float(delta[1]),
            complete_tile_matrix=comp)
    args.receipt.write_text(json.dumps(dict(jar_sha256=args.jar_sha256,bridge_sha256=sha(bridge),
        threshold_boundary={"values":["NaN","-Inf","nextafter(0.5,0)","0.5","nextafter(0.5,1)","Inf"],
                            "doublet":doublet.tolist(),"singlet":singlet.tolist()},
        control=json.loads((ctrl/"selection.json").read_text()),comparisons=records),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("work","runtime","output","receipt"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    run(p.parse_args())
