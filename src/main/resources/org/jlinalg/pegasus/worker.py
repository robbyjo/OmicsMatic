"""Transport for the Pegasus library and the single-sample 1.5.0 clustering command."""
import hashlib
import json
import logging
import shutil
import sys
import tempfile
import warnings
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

QC_KEYS = ("min-genes", "max-genes", "min-umis", "max-umis", "mito-prefix", "percent-mito")


def names_hash(index):
    digest = hashlib.sha256()
    for value in index:
        name = str(value).encode("utf8")
        digest.update(len(name).to_bytes(8, "big"))
        digest.update(name)
    return digest.hexdigest()


def describe(obj):
    return {"cells": int(obj.n_obs), "features": int(obj.n_vars),
            "obs_names_sha256": names_hash(obj.obs_names), "var_names_sha256": names_hash(obj.var_names)}


class UpstreamWarnings(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.messages = {}

    def emit(self, record):
        self.messages[record.getMessage()] = None


def cluster(cfg, directory, output):
    # This class uses the upstream console entry point's docopt parser and pipeline.
    from pegasus.commands.Clustering import Clustering
    method = cfg["method"]
    import_module("leidenalg" if method == "leiden" else "louvain")
    args = ["cluster", "--output-h5ad", "--" + method]
    options = {key: key for key in QC_KEYS}
    options.update({"components": "pca-n", "neighbors": "knn-K", "top-features": "select-hvf-ngenes",
                    "resolution": method + "-resolution", "seed": "random-state", "threads": "threads"})
    for key, flag in options.items():
        if key in cfg:
            args += ["--" + flag, str(cfg[key])]
    if cfg.get("no-hvf"):
        args.append("--no-select-hvf")
    with tempfile.TemporaryDirectory(dir=directory) as scratch:
        prefix = Path(scratch) / "sample"
        Clustering(args + [cfg["input"], str(prefix)]).execute()
        objects = list(Path(scratch).glob("sample.*.h5ad"))
        if len(objects) != 1:
            raise ValueError("Expected one RNA modality from one sample; provide a single-modality H5AD")
        shutil.move(objects[0], output)
    return {"method": method, "upstream_command": args, "label": method + "_labels",
            "required_obs": [method + "_labels"], "required_obsm": ["X_pca"]}


def check_counts(data):
    import numpy as np
    from scipy import sparse
    values = data.X.data if sparse.issparse(data.X) else np.asarray(data.X).reshape(-1)
    for start in range(0, values.size, 1_000_000):
        block = values[start:start + 1_000_000]
        if not np.all(np.isfinite(block)) or np.any(block < 0):
            raise ValueError("Supply finite, nonnegative counts in the selected RNA matrix")


def r045(cfg, data, pg):
    mode = cfg["hvf-mode"]
    if mode == "published":
        try:
            pg.highly_variable_features(data, consider_batch=True)
        except TypeError as exc:
            if "consider_batch" not in str(exc):
                raise
            raise ValueError("The authors used consider_batch=True. Pegasus 1.5.0 rejects this keyword. "
                             "Use --hvf-mode channel to explicitly request batch='Channel' instead.") from exc
    else:
        if "Channel" not in data.obs:
            raise ValueError("Supply Channel metadata for the explicitly selected batch='Channel' adaptation")
        warnings.warn("R045 compatibility option uses batch='Channel' for the published consider_batch=True keyword.")
        pg.highly_variable_features(data, batch="Channel", n_jobs=cfg.get("threads", 1))
    jobs = cfg.get("threads", 1)
    seed = cfg.get("seed", 0)
    pg.pca(data, n_jobs=jobs, random_state=seed)
    if "Channel" in data.obs and data.obs["Channel"].nunique() > 1:
        import_module("harmony")
    rep = pg.run_harmony(data, n_jobs=jobs, random_state=seed)
    if rep == "pca":
        warnings.warn("Pegasus returned uncorrected PCA from run_harmony for these Channel groups.")
    pg.neighbors(data, rep=rep, full_speed=True, n_jobs=jobs, random_state=seed)
    import_module("leidenalg")
    pg.leiden(data, rep=rep, random_state=seed)
    pg.umap(data, rep=rep, full_speed=True, n_jobs=jobs, random_state=seed)
    return {"hvf_mode": mode, "representation": rep, "full_speed": True, "label": "leiden_labels",
            "required_obs": ["leiden_labels"], "required_obsm": ["X_pca", "X_" + rep, "X_umap"]}

def analyze(cfg, data, pg):
    op = cfg["operation"]
    seed = cfg.get("seed", 0)
    threads = cfg.get("threads", 1)
    if op == "r045-original":
        return r045(cfg, data, pg)
    if op == "qc-original":
        opts = {key.replace("-", "_"): cfg[key] for key in QC_KEYS if key in cfg}
        check_counts(data)
        if cfg.get("select-singlets"):
            if "demux_type" not in data.obs:
                raise ValueError("--select-singlets requires the demux_type observation column")
            opts["select_singlets"] = True
        pg.qc_metrics(data, **opts)
        passed = int(data.obs["passed_qc"].sum())
        if cfg.get("filter"):
            if not passed:
                raise ValueError("No cells passed the requested QC thresholds; review the input metrics")
            pg.filter_data(data)
        return {"passed_qc": passed, "filtered": cfg.get("filter", False), "thresholds": opts,
                "required_obs": ["n_genes", "n_counts"]}
    if op == "normalize-original":
        check_counts(data)
        pct = cfg.get("percent-cells", 0.05)
        total = cfg.get("norm-count", 100000.0)
        pg.identify_robust_genes(data, percent_cells=pct)
        if not data.var["robust"].any():
            raise ValueError("No robust genes under the requested percent-cells threshold")
        pg.log_norm(data, norm_count=total)
        return {"percent_cells": pct, "norm_count": total, "robust_genes": int(data.var["robust"].sum()),
                "required_var": ["robust", "highly_variable_features"]}
    if op == "doublets-original":
        channel = cfg.get("channel-attr")
        group = cfg.get("clust-attr")
        minimum = cfg.get("min-cells", 100)
        for col in (channel, group):
            if col is not None and (col not in data.obs or data.obs[col].isna().any()):
                raise ValueError(f"Supply an existing observation column with complete labels for {col!r}")
        sizes = data.obs[channel].value_counts() if channel is not None else {"all cells": data.shape[0]}
        skipped = {str(key): int(n) for key, n in sizes.items() if 0 < n < minimum}
        if skipped:
            warnings.warn(f"Pegasus skips doublet estimation for groups smaller than {minimum} cells: {skipped}. "
                          "Their zero scores are upstream placeholders.")
        pg.infer_doublets(data, channel_attr=channel, clust_attr=group, min_cell=minimum,
                          expected_doublet_rate=cfg.get("expected-rate"), n_prin_comps=cfg.get("components", 30),
                          n_jobs=threads, random_state=seed, plot_hist=None)
        if cfg.get("mark"):
            pg.mark_doublets(data)
        return {"channel": channel, "cluster": group, "min_cells": minimum, "skipped_small_groups": skipped,
                "marked": cfg.get("mark", False), "predicted_doublets": int(data.obs["pred_dbl"].sum()),
                "required_obs": ["doublet_score", "pred_dbl"] + (["demux_type"] if cfg.get("mark") else [])}
    if op == "signature-original":
        bins = cfg.get("bins", 50)
        if data.shape[1] <= bins:
            raise ValueError("Signature scoring requires more features than --bins")
        from pegasus.tools import load_signatures_from_file, predefined_signatures
        panel = cfg["signature"]
        sets = load_signatures_from_file(predefined_signatures[panel])
        names = {"cell_cycle_human": ["G1/S", "G2/M"], "mitochondrial_genes_human": ["mito_genes", "mito_ribo"],
                 "ribosomal_genes_human": ["ribo_genes"]}[panel]
        overlap = {name: int(data.var_names.isin(sets[name]).sum()) for name in names}
        required = [name for name in names if overlap[name]]
        if not required or (panel == "cell_cycle_human" and len(required) < 2):
            raise ValueError(f"Insufficient overlap with {panel}: {overlap}. Check human gene symbols.")
        if len(required) < len(names):
            warnings.warn(f"Signature components without measured genes were skipped: {overlap}")
        pg.calc_signature_score(data, panel, n_bins=bins, random_state=seed)
        if panel == "cell_cycle_human":
            required.append("cycle_diff")
        return {"signature": panel, "bins": bins, "gene_overlap": overlap, "required_obs": required}
    pcs = cfg.get("components", 30 if op == "atlas-original" else 50)
    features = cfg.get("features", "highly_variable_features")
    match = {}
    if "feature-list" in cfg:
        import gzip
        path = Path(cfg["feature-list"])
        opener = gzip.open if path.suffix.lower() == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig") as reader:
            wanted = {line.rstrip("\r\n") for line in reader}
        if not wanted or "" in wanted:
            raise ValueError("--feature-list requires one nonempty exact feature ID per line")
        present = set(data.var_names).intersection(wanted)
        if not present:
            raise ValueError("No feature-list IDs occur in the input variable index")
        if len(present) != len(wanted):
            warnings.warn(f"{len(wanted) - len(present)} feature-list IDs absent from the input index.")
        features = "highly_variable_features"
        data.var[features] = data.var.index.isin(wanted)
        match = {"feature_list_unique": len(wanted), "feature_list_unique_matched": len(present),
                 "feature_positions_selected": int(data.var[features].sum())}
    if features != "all" and features not in data.var:
        raise ValueError(f"Missing feature mask {features}. Supply an annotated mask or --features all")
    pg.pca(data, n_components=pcs, features=None if features == "all" else features,
           n_jobs=threads, random_state=seed)
    if op == "pca-original":
        return {"requested_components": pcs, "features": features, "required_obsm": ["X_pca"]}
    import_module("harmony")
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot
    cols = ["n_counts", "percent_mito", "cycle_diff"]
    if any(name not in data.obs for name in cols + ["Source"]):
        raise ValueError("Atlas integration needs numeric n_counts, percent_mito, cycle_diff, and Source in obs")
    if data.obs["Source"].nunique() < 2:
        raise ValueError("Atlas Harmony correction requires at least two Source batches")
    pg.elbowplot(data)
    pyplot.close("all")
    retained = min(int(data.uns["pca_ncomps"]), pcs)
    regressed = pg.regress_out(data, attrs=cols, rep="pca")
    rep = pg.run_harmony(data, batch="Source", rep=regressed, n_comps=retained,
                         max_iter_harmony=20, n_jobs=threads, random_state=seed)
    k = cfg.get("neighbors", 100)
    pg.neighbors(data, K=k, rep=rep, n_comps=retained, n_jobs=threads,
                 random_state=seed, use_cache=False, dist="l2")
    pg.umap(data, rep=rep, rep_ncomps=retained, n_neighbors=k, n_jobs=threads, random_state=seed)
    return {**match, "requested_components": pcs, "retained_components": retained, "neighbors": k, "batch": "Source",
            "max_iter_harmony": 20, "regressed": cols, "required_obsp": ["W_" + rep],
            "required_obsm": ["X_pca", "X_" + regressed, "X_" + rep, "X_umap"]}

def execute(cfg, directory):
    installed = version("pegasuspy")
    if installed != cfg["expected-version"]:
        raise ImportError(f"Expected pegasuspy {cfg['expected-version']}, found {installed}")
    import anndata
    import pegasus as pg
    import pegasusio as pio
    output = directory / "data.h5ad"
    source = anndata.read_h5ad(cfg["input"], backed="r")
    try:
        initial = describe(source)
        if min(initial["cells"], initial["features"]) == 0:
            raise ValueError("Supply a nonempty H5AD with cells by RNA features")
    finally:
        source.file.close()
    capture = UpstreamWarnings()
    logger = logging.getLogger()
    logger.addHandler(capture)
    try:
        with warnings.catch_warnings(record=True) as emitted:
            warnings.simplefilter("default")
            if cfg["operation"] == "cluster-original":
                details = cluster(cfg, directory, output)
            else:
                data = pio.read_input(cfg["input"])
                if len(data.list_data()) != 1:
                    raise ValueError("Supply a single RNA modality")
                details = analyze(cfg, data, pg)
                obj = data.current_data().to_anndata()
                # This dense working cache can be regenerated from X.
                for key in list(obj.uns):
                    if key.startswith("_tmp_fmat_"):
                        del obj.uns[key]
                obj.write_h5ad(output, compression="gzip")
                del obj, data
            loaded = anndata.read_h5ad(output, backed="r")
            try:
                result = describe(loaded)
                if min(result["cells"], result["features"]) == 0:
                    raise ValueError("Pegasus generated an empty result")
                for slot in ("obs", "var", "obsm", "obsp"):
                    for key in details.get("required_" + slot, []):
                        if key not in getattr(loaded, slot):
                            raise ValueError(f"Pegasus did not produce {slot}[{key!r}]; inspect the input and runtime log")
                if "label" in details:
                    labels = loaded.obs[details["label"]]
                    details["clusters"] = int(labels.nunique())
                    if not details["clusters"] or labels.isna().any():
                        raise ValueError("Not all retained observations received a cluster label")
            finally:
                loaded.file.close()
        notices = list(dict.fromkeys([*capture.messages, *(str(w.message) for w in emitted)]))
    finally:
        logger.removeHandler(capture)
    summary = {"operation": cfg["operation"], "pegasus_version": installed, "pegasusio_version": version("pegasusio"),
               "input": initial, "output": result, "details": details, "warnings": notices, "readback_verified": True}
    (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    try:
        job = Path(sys.argv[1])
        execute(json.loads(job.read_text(encoding="utf8")), job.parent)
    except (ImportError, PackageNotFoundError) as exc:
        print(f"Missing Pegasus runtime or dependency: {exc}. Install pegasuspy and the dependencies for this operation.", file=sys.stderr)
        sys.exit(3)
    except (Exception, SystemExit) as exc:
        print(f"Pegasus operation failed ({type(exc).__name__}): {exc}", file=sys.stderr)
        sys.exit(2)
