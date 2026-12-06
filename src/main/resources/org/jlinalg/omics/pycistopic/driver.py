"""Read named, sparse accessibility data using public pycisTopic APIs. No upstream code is bundled."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace


def opened(path, mode):
    path = Path(path)
    with path.open("rb") as fh:
        compressed = fh.read(2) == b"\x1f\x8b"
    options = {"encoding": "utf-8-sig", "newline": ""} if "t" in mode else {}
    return (gzip.open if compressed else open)(path, mode, **options)


def names(path, regions, bed_names=None):
    result = []
    with opened(path, "rt") as stream:
        for line in stream:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) == 1:
                name = fields[0]
            elif regions and len(fields) >= 3:
                chrom, start, end = fields[:3]
                if not chrom or not start.isdecimal() or not end.isdecimal() or int(end) <= int(start):
                    raise ValueError(f"Invalid BED interval in {path}: {fields[:3]}")
                name = f"{chrom}:{start}-{end}"
            else:
                raise ValueError(f"Expected one identifier per line in {path}")
            if not name or any(ord(c) < 32 for c in name):
                raise ValueError(f"Empty or invalid identifier in {path}")
            result.append(name)
            if bed_names is not None: bed_names.append(fields[3] if len(fields)>3 else "")
    if not result or len(set(result)) != len(result):
        raise ValueError(f"Empty or duplicate identifiers in {path}")
    return result


def accessibility(config):
    import numpy as np
    from scipy import io, sparse
    from pycisTopic.cistopic_class import create_cistopic_object

    bed_names = []
    regions = names(config["regions"], True, bed_names)
    cells = names(config["cells"], False)
    with opened(config["matrix"], "rb") as stream:
        header = stream.readline().lower().split()
        if (len(header) != 5 or header[:3] != [b"%%matrixmarket", b"matrix", b"coordinate"]
                or header[3] not in (b"integer", b"pattern", b"real") or header[4] != b"general"):
            raise ValueError("Supply a general coordinate Matrix Market file with nonnegative integer counts.")
        stream.seek(0)
        matrix = io.mmread(stream).tocoo(copy=False)
    if matrix.shape != (len(regions), len(cells)):
        raise ValueError(f"Matrix layout {matrix.shape} does not match {len(regions)} regions x {len(cells)} cells.")
    values = matrix.data
    if (not np.isfinite(values).all() or (values < 0).any() or (values > np.iinfo(np.int32).max).any()
            or not np.equal(values, np.floor(values)).all()):
        raise ValueError("Fragment counts must be finite nonnegative integers in the upstream int32 range.")
    matrix = sparse.csr_matrix((values.astype(np.int64), (matrix.row, matrix.col)), shape=matrix.shape)
    matrix.eliminate_zeros()
    if not matrix.nnz or matrix.data.max() > np.iinfo(np.int32).max:
        raise ValueError("The input has no accessible positions or a combined fragment count exceeds int32.")
    matrix = matrix.astype(np.int32)
    obj = create_cistopic_object(matrix, cell_names=cells, region_names=regions, tag_cells=False,
                                 is_acc=config["is-acc"], project=config["project"])
    if list(obj.cell_names) != cells:
        raise ValueError("Unexpected change in cell identities or ordering during upstream object creation.")
    selected = set(obj.region_names)
    if [r for r in regions if r in selected] != list(obj.region_names) or not selected:
        raise ValueError("Invalid or empty region lineage after upstream accessibility filtering.")
    stats = {"input_regions": len(regions), "retained_regions": len(selected), "cells": len(cells),
             "nonzero_fragment_entries": int(matrix.nnz), "accessible_entries": int(obj.binary_matrix.nnz),
             "fragments": int(matrix.sum(dtype=np.int64)), "accessibility_threshold": config["is-acc"]}
    return obj, regions, bed_names, stats


def export_matrix(frame, path, axis, ids, topics, sum_axis):
    import numpy as np

    if list(frame.index) != list(ids) or list(frame.columns) != topics:
        raise ValueError(f"Upstream {axis} matrix lost its named rows or topics.")
    values = frame.to_numpy()
    if (not np.isfinite(values).all() or (values < 0).any()
            or not np.allclose(values.sum(axis=sum_axis), 1.0, rtol=1e-5, atol=1e-8)):
        raise ValueError(f"Invalid probabilities or normalization in upstream {axis} matrix.")
    frame.to_csv(path, sep="\t", index_label=axis, float_format="%.17g")


def fit(config, root, scratch, warnings):
    import numpy as np
    import pandas as pd
    from pycisTopic.lda_models import CistopicLDAModel, run_cgs_models, run_cgs_models_mallet

    obj, regions, bed_names, stats = accessibility(config)
    kept = set(obj.region_names)
    removed = [region for region in regions if region not in kept]
    with (root/"region-lineage.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["input_row","region","bed_name","retained"])
        writer.writerows((i,region,bed_name,"true" if region in kept else "false")
                         for i,(region,bed_name) in enumerate(zip(regions,bed_names),1))

    with (root / "removed-regions.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["region", "reason"])
        writer.writerows((r, "no accessible cell at threshold") for r in removed)
    if removed:
        warnings.append(f"Upstream excluded {len(removed)} regions with no accessible cells. See results/removed-regions.tsv.")
    if not (obj.binary_matrix.sum(axis=0).A1 > 0).all():
        warnings.append("Some cells have no accessible regions. Inspect cell probabilities and evaluation metrics.")
    common = dict(n_cpu=config["workers"], n_iter=config["iterations"], random_state=config["seed"],
                  alpha=config["alpha"], eta=config["eta"], alpha_by_topic=config["alpha-by-topic"],
                  eta_by_topic=config["eta-by-topic"], top_topics_coh=config["top-topics-coh"])
    backend = config["backend"]
    metric_names = ["Arun_2010", "Cao_Juan_2009", "Mimno_2011", "loglikelihood"]
    metric_rows = []
    out = root / "models"
    out.mkdir()
    # MALLET parallelizes within each fit; Ray schedules separate candidates concurrently.
    # Release each batch after export to bound retained dense output matrices.
    def batches():
        import tempfile
        if backend == "mallet":
            for k in config["topics"]:
                with tempfile.TemporaryDirectory(prefix=f"mallet-{k}-", dir=scratch) as tmp:
                    fitted = run_cgs_models_mallet(obj, n_topics=[k], tmp_path=tmp, mallet_path=config["mallet"],
                                                  save_path=None, reuse_corpus=False, **common)
                yield [k], fitted
                del fitted
        else:
            import ray
            workers = config["workers"]
            for start in range(0, len(config["topics"]), workers):
                ks = config["topics"][start:start+workers]
                with tempfile.TemporaryDirectory(prefix="pct-ray-") as temp:
                    try:
                        yield ks, run_cgs_models(obj, n_topics=ks, include_dashboard=False, _temp_dir=temp, **common)
                    finally:
                        if ray.is_initialized(): ray.shutdown()

    def candidates():
        for counts, models in batches():
            if len(counts) != len(models):
                raise ValueError("The backend returned fewer fitted models than requested.")
            for k, model in zip(counts, models):
                if not isinstance(model, CistopicLDAModel) or model.n_topic != k:
                    raise ValueError(f"The backend did not return the requested {k}-topic model.")
                yield k, model
            del model, models

    for k, model in candidates():
        topics = [f"Topic{i+1}" for i in range(k)]
        directory = out / str(k)
        directory.mkdir()
        export_matrix(model.topic_region, directory / "topic-region.tsv", "region", obj.region_names, topics, 0)
        export_matrix(model.cell_topic.T, directory / "cell-topic.tsv", "cell", obj.cell_names, topics, 1)
        row = {name: float(model.metrics.loc["Metric", name]) for name in metric_names}
        if not np.isfinite(list(row.values())).all():
            warnings.append(f"Upstream returned nonfinite evaluation metrics for K={k}. Inspect results/metrics.tsv before model selection.")
        metric_rows.append({"topics": k, **row})
        for attr, file in (("coherence","coherence"),("marg_topic","marginal-topic"),
                           ("topic_ass","topic-assignments"),("parameters","parameters")):
            table = getattr(model, attr)
            table.to_csv(directory / (file+".tsv"), sep="\t", index=attr == "parameters",
                         float_format="%.17g", na_rep="NaN")
        del model
    pd.DataFrame(metric_rows, columns=["topics"]+metric_names).to_csv(root / "metrics.tsv", sep="\t", index=False,
                                                                       float_format="%.17g", na_rep="NaN")
    stats.update(backend=backend, candidates=config["topics"], selected_topics=config.get("select"),
                 selection="explicit" if "select" in config else "review candidate metrics",
                 region_weight_normalization="sum over regions per topic equals 1",
                 cell_weight_normalization="sum over topics per cell equals 1")
    return stats


def weight_matrix(path):
    import numpy as np
    import pandas as pd
    identifiers = []
    seen = set()
    with opened(path, "rt") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        if len(header)<2 or any(not n for n in header) or len(set(header[1:]))!=len(header)-1:
            raise ValueError("Weights require an identifier column and distinct nonempty topic columns.")
        def entries():
            for row in reader:
                if len(row)!=len(header):
                    raise ValueError(f"Incorrect column count in weight table at line {reader.line_num}.")
                name = row[0]
                if not name or name in seen or any(ord(c)<32 for c in name):
                    raise ValueError(f"Invalid or repeated feature at line {reader.line_num}: {name}")
                identifiers.append(name)
                seen.add(name)
                for field in row[1:]:
                    yield float(field)
        values = np.fromiter(entries(), dtype=float)
    if not identifiers or not np.isfinite(values).all() or (values<0).any():
        raise ValueError("Topic weights require nonempty rows with finite nonnegative values.")
    return pd.DataFrame(values.reshape(len(identifiers), len(header)-1), index=identifiers, columns=header[1:])



def binarize(config, root, warnings):
    import pandas as pd
    from pycisTopic.topic_binarization import binarize_topics
    table = weight_matrix(config["matrix"])
    names_original = table.columns.tolist()
    aliases = [f"Topic{i+1}" for i in range(len(names_original))]
    table.columns = aliases
    predefined = None
    if "thresholds" in config:
        predefined = {}
        with opened(config["thresholds"], "rt") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            if rows.fieldnames != ["topic","threshold"]:
                raise ValueError("Expected threshold TSV header topic, threshold.")
            for row in rows:
                name = row["topic"]
                if name not in names_original: raise ValueError(f"Unknown threshold topic: {name}")
                key = aliases[names_original.index(name)]
                value = float(row["threshold"])
                if key in predefined or not 0 <= value <= 1: raise ValueError(f"Invalid or repeated threshold: {name}")
                predefined[key] = value
    # The upstream routine consumes only its selected_model's distribution and topic assignment table.
    # The view supplies these fields from the caller's named matrix, with no synthetic model statistics.
    target = config["target"]
    view = SimpleNamespace(topic_ass=pd.DataFrame(index=range(len(aliases))))
    if target == "region": view.topic_region = table
    else: view.cell_topic = table.T
    if config["method"]=="ntop" and config["ntop"]>=len(table):
        raise ValueError("The upstream ntop threshold index must be smaller than the number of features.")
    result = binarize_topics(SimpleNamespace(selected_model=view), target=target, method=config["method"],
                             smooth_topics=config["smooth"], ntop=config["ntop"], nbins=config["nbins"],
                             predefined_thr=predefined, plot=False)
    counts = {}
    with (root / "members.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["topic","feature","score"])
        for name, alias in zip(names_original, aliases):
            frame = result[alias]
            if list(frame.columns) != [alias] or not frame.index.is_unique or not frame.index.isin(table.index).all():
                raise ValueError(f"Upstream labels do not match the matrix for {name}.")
            counts[name] = len(frame)
            writer.writerows((name, feature, format(score,".17g")) for feature,score in frame[alias].items())
    if any(n==0 for n in counts.values()):
        warnings.append("At least one topic returned no members at the upstream threshold. Inspect topic membership counts.")
    return {"target":target, "method":config["method"], "smooth":config["smooth"], "features":len(table),
            "counts":counts, "topic_order":names_original}

def run():
    import importlib.metadata as meta
    import warnings as pywarnings
    import pycisTopic

    config = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    scratch = Path(sys.argv[1]).resolve().parent
    root = scratch / "results"
    root.mkdir()
    warnings = []
    versions = {}
    for package in ("pycisTopic", "numpy", "scipy", "pandas", "lda", "ray", "gensim", "tmtoolkit", "pyscenic"):
        try: versions[package] = meta.version(package)
        except meta.PackageNotFoundError: pass
    if versions.get("pycisTopic") != "2.0a0":
        raise ImportError("Select a Python environment with the supported pycisTopic 2.0a0 installation.")
    qualified = {"cistopic_class": "06db8c8ebb6771f8c3df89e69c970d3eca020a63903ee124568da489c17ee6bc",
                 "lda_models": "43222da8587c27b08c1f17dfe968d8fad2e82f78ee5f616ae1536c276a7f4684",
                 "topic_binarization": "ead518b4cfb277dff9a8612c7b9cdf56e01eb5ae84e82c803b7d8de9323e63db"}
    package = Path(pycisTopic.__file__).resolve().parent
    sources = {name: hashlib.sha256((package/(name+".py")).read_bytes()).hexdigest() for name in qualified}
    if sources != qualified:
        warnings.append("Installed pycisTopic sources differ from the qualified dca4bb6 revision. Inspect source hashes before comparing results.")
    with pywarnings.catch_warnings(record=True) as origin:
        pywarnings.simplefilter("once", RuntimeWarning)
        if config["operation"]=="fit": result=fit(config,root,scratch,warnings)
        else: result=binarize(config,root,warnings)
        warnings.extend(sorted({str(w.message) for w in origin if issubclass(w.category, RuntimeWarning)}))
    report = {"operation": config["operation"], "python": sys.version, "versions":versions,
              "upstream_source_sha256": sources, "settings": config, "outputs": result, "warnings":warnings}
    (root / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    if warnings: (scratch/"warnings.txt").write_text("\n".join(warnings)+"\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        run()
    except (ImportError, ModuleNotFoundError) as error:
        print(f"SKIP3. Missing or incompatible pycisTopic runtime dependency: {error}. Select a prepared Python environment.", file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        import traceback
        traceback.print_exc()
        print(f"FAIL2. {type(error).__name__}: {error}", file=sys.stderr)
        sys.exit(2)
