/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Invokes the installed, version-checked LIANA+ without bundling the provider or resource. */
final class LianaPlusRuntime {
    private LianaPlusRuntime() {}
    static final String SCRIPT = """
            import sys, os, hashlib, importlib.metadata as md
            from pathlib import Path
            os.environ.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg")
            mode, value = sys.argv[1:]
            try:
                if md.version("liana") != "1.0.4":
                    raise ImportError("Required liana==1.0.4, found " + md.version("liana"))
                import liana as li
                import pandas as pd
                import scanpy as sc
                import numpy as np
                import scipy.sparse as sp
                if mode == "programs":
                    import kneed
                packages = ["liana","scanpy","anndata","numpy","scipy","scikit-learn","pandas","numba","mudata","plotnine"]
                if mode == "programs":
                    packages.append("kneed")
                resource = Path(li.__file__).parent / "resource" / "omni_resource.csv"
                if mode == "infer" and not resource.is_file():
                    raise ImportError("Reinstall liana with its bundled consensus resource")
                with open("versions.tsv","w",encoding="utf8") as f:
                    print("package","version",sep="\\t",file=f)
                    print("python",sys.version.split()[0],sep="\\t",file=f)
                    for p in packages:
                        print(p,md.version(p),sep="\\t",file=f)
                    if mode == "infer":
                        print("omni_resource_sha256",hashlib.sha256(resource.read_bytes()).hexdigest(),sep="\\t",file=f)
            except Exception as e:
                print("LIANA+ dependency check failed:",e,file=sys.stderr)
                sys.exit(3)

            def write(data, name, index=False):
                data.to_csv(name + ".tsv", sep="\\t", index=index, float_format="%.17g")

            if mode == "infer":
                a = sc.read_h5ad(value)
                label = "level_3_annot"
                if not a.obs_names.is_unique or not a.var_names.is_unique:
                    raise ValueError("Supply unique cell barcodes and human gene symbols")
                if "raw" not in a.layers:
                    raise ValueError("Supply untransformed counts in layers['raw']")
                for key in [label,"donorID_unified","disease_simple"]:
                    if key not in a.obs or a.obs[key].isna().any():
                        raise ValueError("Supply complete " + key + " metadata")
                    vals = a.obs[key].astype(str)
                    if vals.str.contains(r"[&\\r\\n\\t]").any() or (vals.str.strip() != vals).any() or (vals == "").any():
                        raise ValueError("Check blanks, spaces and reserved characters in " + key)
                groups = a.obs[label].unique()
                neck, stem = "Mucous_gland_neck", "Epithelial_stem"
                pairs = [(s,t) for s in groups for t in groups if s == neck or t in (neck,stem)]
                if not pairs:
                    raise ValueError("Expected Mucous_gland_neck or Epithelial_stem in level_3_annot")
                a.obs["donor_disease"] = a.obs.donorID_unified.astype(str) + "&" + a.obs.disease_simple.astype(str)
                rng = np.random.default_rng(1337)
                picked = []
                for _, block in a.obs.groupby([label,"donor_disease"], sort=True, observed=False):
                    ids = block.index
                    picked.extend(ids if len(ids) <= 50 else rng.choice(ids, 50, replace=False))
                x = a[a.obs_names.isin(picked)].copy()
                matrix = x.layers["raw"]
                data = matrix.data if sp.issparse(matrix) else matrix
                if not np.isfinite(data).all() or (data < 0).any() or (data != np.floor(data)).any():
                    raise ValueError("Invalid raw counts. Supply nonnegative finite integers")
                x.X = sp.csr_matrix(matrix, copy=True)
                if np.any(x.X.sum(axis=1).A1 == 0):
                    raise ValueError("Remove zero-count cells before subsampling")
                sc.pp.normalize_total(x,target_sum=1e4)
                sc.pp.log1p(x)
                x.obs["cell_type"] = x.obs[label]
                write(pd.DataFrame({"cell":x.obs_names, "group":x.obs[label].to_numpy()}),"cells")
                pairs = pd.DataFrame(pairs,columns=["source","target"])
                write(pairs,"requested_pairs")
                li.mt.rank_aggregate(x, groupby=label, groupby_pairs=pairs, expr_prop=0.05, use_raw=False,
                                     n_perms=1000, n_jobs=1, return_all_lrs=False, verbose=True)
                table = x.uns["liana_res"]
                if table.empty:
                    raise ValueError("No interactions passed. Check labels, symbol overlap and cell counts")
                write(table,"interactions")
            else:
                matrix = pd.read_csv("matrix.tsv", sep="\\t", index_col=0, keep_default_na=False, float_precision="round_trip")
                matrix = matrix.astype(np.float32)
                if not np.isfinite(matrix.values).all() or matrix.max().max() <= 0:
                    raise ValueError("Check lr_means for a positive, finite float32 matrix")
                W, H, errors, rank = li.multi.nmf(df=matrix, k_range=range(1, 41), max_iter=1000, random_state=1337)
                if rank is None:
                    raise ValueError("LIANA found no knee across 40 ranks. Check interactions and cell-pair coverage")
                names = [f"Factor{i + 1}" for i in range(rank)]
                write(pd.DataFrame(W,index=matrix.index,columns=names),"factor_scores",True)
                write(pd.DataFrame(H,index=matrix.columns.rename("lr"),columns=names),"factor_loadings",True)
                write(errors,"errors")
                Path("rank.txt").write_text(str(rank) + "\\n",encoding="utf8")
            """;
}
