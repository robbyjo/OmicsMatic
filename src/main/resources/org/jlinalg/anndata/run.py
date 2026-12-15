"""OmicsMatic transport for the installed anndata package. Scientific operations run upstream."""
import csv
import gc
import gzip
import hashlib
import json
import inspect
import sys
import warnings
from pathlib import Path


def axis_hash(names):
    digest = hashlib.sha256()
    for name in names:
        data = str(name).encode("utf-8")
        digest.update(len(data).to_bytes(8, "big"))
        digest.update(data)
    return digest.hexdigest()


def describe(obj):
    slots = {key: list(getattr(obj, key).keys()) for key in
             ("obs", "var", "layers", "obsm", "varm", "obsp", "varp", "uns")}
    return {"n_obs": obj.n_obs, "n_vars": obj.n_vars, "unique_obs_names": obj.obs_names.is_unique,
            "unique_var_names": obj.var_names.is_unique, "slots": slots, "has_raw": obj.raw is not None,
            "obs_names_sha256": axis_hash(obj.obs_names), "var_names_sha256": axis_hash(obj.var_names)}


def table(path, pd):
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        records = csv.reader(handle, delimiter="\t", strict=True)
        header = next(records, [])
        if not header or len(set(header)) != len(header) or any(not name.strip() for name in header):
            raise ValueError(f"{Path(path).name}: supply a TSV header with distinct, nonempty names")
        def checked_rows():
            for record in records:
                if len(record) != len(header) or not record[0].strip():
                    raise ValueError(f"{Path(path).name}: invalid row width or empty cell ID at line {records.line_num}")
                yield record
        frame = pd.DataFrame.from_records(checked_rows(), columns=header).set_index(header[0])
    if frame.empty and not len(frame.index):
        raise ValueError(f"{Path(path).name}: expected at least one cell")
    if not frame.index.is_unique:
        raise ValueError(f"{Path(path).name}: cell identifiers must be unique")
    return frame


def numeric(series, np):
    # Parse text straight to binary64 so a 17-digit round trip preserves measured values.
    values = series.where(~series.isin(["", "NA", "NaN"]), np.nan).astype(np.float64)
    if np.isinf(values.values).any():
        raise ValueError(f"Infinite value in column {series.name}")
    return values


def columns(opts, key):
    if key not in opts:
        return []
    fields = opts[key].split(",")
    if any(not field for field in fields) or len(set(fields)) != len(fields):
        raise ValueError("--" + key + " needs distinct, nonempty comma-separated field names")
    return fields


def create(opts, ad, pd, np):
    matrix = table(opts["matrix"], pd)
    obs = table(opts["obs"], pd)
    if not matrix.shape[1]:
        raise ValueError("Supply at least one marker column in --matrix")
    if len(matrix.index) != len(obs.index) or not matrix.index.isin(obs.index).all():
        raise ValueError("Matrix and observation metadata require identical cell ID sets")
    obs = obs.loc[matrix.index].copy()
    spatial = columns(opts, "spatial-columns")
    if spatial and len(spatial) != 2:
        raise ValueError("--spatial-columns needs two numeric coordinates in x,y order")
    numeric_fields = set(columns(opts, "obs-numeric")) | set(spatial)
    if not numeric_fields.issubset(obs.columns):
        raise ValueError("Unknown numeric or spatial metadata field: " + ", ".join(sorted(numeric_fields - set(obs.columns))))
    for field in obs.columns:
        if field in numeric_fields:
            obs[field] = numeric(obs[field], np)
        else:
            # Categorical storage preserves exact labels, leading zeros and genuinely missing entries.
            obs[field] = pd.Categorical(obs[field].where(obs[field] != ""))
    x = matrix.apply(lambda col: numeric(col, np)).to_numpy(dtype=np.float64)
    # Older releases otherwise cast float64 X to float32 implicitly.
    typed = {"dtype": x.dtype} if "dtype" in inspect.signature(ad.AnnData).parameters else {}
    obj = ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=matrix.columns.copy()), **typed)
    if spatial:
        obj.obsm["spatial"] = obs[spatial].to_numpy(dtype=np.float64)
    return obj


def concatenate(opts, objects, ad):
    methods = {k: None if opts[k] == "none" else opts[k]
               for k in ("merge", "uns-merge") if k in opts}
    if opts.get("api", "modern") == "legacy":
        args = {"join": "inner"}
        if "label" in opts:
            args["batch_key"] = opts["label"]
        if "index-unique" in opts:
            args["index_unique"] = opts["index-unique"]
        if "uns-merge" in opts:
            args["uns_merge"] = methods["uns-merge"]
        if not hasattr(objects[0], "concatenate"):
            raise ModuleNotFoundError("This installed AnnData lacks its legacy concatenate method. Supply a version supporting it.")
        return objects[0].concatenate(*objects[1:], **args)
    if not hasattr(ad, "concat"):
        raise ModuleNotFoundError("This installed AnnData lacks anndata.concat. Supply a release supporting that API.")
    return ad.concat(dict(zip(opts["keys"], objects)), axis=0, join="inner", label=opts.get("label"),
                     index_unique=opts.get("index-unique"), merge=methods.get("merge"),
                     uns_merge=methods.get("uns-merge"), pairwise=opts.get("pairwise", "false") == "true")


def run(config, out):
    import anndata as ad
    import numpy as np
    import pandas as pd
    from importlib.metadata import version
    installed = version("anndata")
    expected = config.get("expected-version")
    if expected and installed != expected:
        raise ModuleNotFoundError(f"Expected anndata {expected}, found {installed}. Supply the matching --python or change --expected-version.")
    op = config["operation"]
    reader = getattr(ad, "read_h5ad", None) or ad.io.read_h5ad
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("default")
        if op == "create-original":
            obj = create(config, ad, pd, np)
            inputs = [dict(describe(obj), key="matrix")]
        else:
            objects = [reader(path) for path in config["paths"]]
            inputs = [dict(describe(o), key=k) for k, o in zip(config["keys"], objects)]
            obj = objects[0] if op == "roundtrip-original" else concatenate(config, objects, ad)
            del objects
        output = describe(obj)
        compression = config.get("compression", "none")
        target = out / "data.h5ad"
        obj.write_h5ad(target, compression=None if compression == "none" else compression)
        del obj
        gc.collect()
        checked = reader(target, backed="r")
        try:
            reread = describe(checked)
            for key in ("n_obs", "n_vars", "unique_obs_names", "unique_var_names", "has_raw",
                        "obs_names_sha256", "var_names_sha256"):
                if reread[key] != output[key]:
                    raise ValueError("H5AD write/read verification failed for " + key)
            if any(set(reread["slots"][k]) != set(output["slots"][k]) for k in output["slots"]):
                raise ValueError("H5AD write/read verification found different annotation keys")
        finally:
            checked.file.close()
    emitted = list(dict.fromkeys(str(w.message) for w in messages))
    if op == "concat-original":
        if not output["n_vars"]:
            emitted.append("The inner join produced zero shared variables. Check exact feature identifiers and annotation versions.")
        for inp in inputs:
            inp["excluded_variables"] = inp["n_vars"] - output["n_vars"]
    if not output["unique_obs_names"]:
        emitted.append("Observation identifiers are repeated. Use --index-unique for concatenation when batch labels distinguish these cells.")
    summary = {"operation": op, "version": installed, "inputs": inputs, "output": output,
               "warnings": emitted, "compression": compression, "write_read_verified": True}
    if op == "concat-original":
        summary["api"] = config.get("api", "modern")
        summary["join"] = "inner"
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        run(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")), Path(sys.argv[2]))
    except ImportError as exc:
        print(f"AnnData dependency unavailable: {exc}. Supply --python from a compatible installed AnnData environment.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"AnnData operation failed ({type(exc).__name__}): {exc}", file=sys.stderr)
        sys.exit(2)
