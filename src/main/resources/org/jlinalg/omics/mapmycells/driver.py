"""Invoke the installed Allen mapper and reconcile the original CSV with H5AD observations."""
import csv
import hashlib
import importlib.metadata
import itertools
import json
from pathlib import Path
import sys

VERSION = "1.5.5"
INSTALL = ("Use a private environment with AllenInstitute/cell_type_mapper v1.5.5 "
           "(d79f2a5a0780170be392da3ba0e7d0eb86a36238) and its dependencies.")


def query_ids(query, h5py, read_elem):
    with h5py.File(query, "r") as handle:
        obs = handle["obs"]
        key = obs.attrs.get("_index", "_index")
        if isinstance(key, bytes):
            key = key.decode("utf-8")
        ids = [str(x) for x in read_elem(obs[key])]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Provide nonempty, unique cell IDs in the query H5AD obs index")
    return ids


def reconcile(ids, output):
    with output.open(newline="", encoding="utf-8") as src:
        header = next((line for line in src if not line.startswith("#")), None)
        if header is None:
            raise ValueError("The original mapper CSV contains no header")
        reader = csv.DictReader(itertools.chain((header,), src))
        if "cell_id" not in reader.fieldnames:
            raise ValueError("The original CSV is missing cell_id")
        columns = reader.fieldnames
        observed = [row["cell_id"] for row in reader]
    if len(observed) != len(ids) or set(observed) != set(ids):
        raise ValueError("The original CSV cell identifiers differ from the H5AD obs index")
    digest = hashlib.sha256()
    for raw in sorted(x.encode("utf-8") for x in ids):
        digest.update(len(raw).to_bytes(8, "big"))
        digest.update(raw)
    return {"query_cells": len(ids), "csv_cells": len(observed), "csv_columns": columns,
            "csv_in_query_order": observed == ids, "cell_ids_sha256": digest.hexdigest()}


def main(request):
    try:
        import cell_type_mapper
        version = importlib.metadata.version("cell_type_mapper")
        if version != VERSION or cell_type_mapper.__version__ != VERSION:
            print(f"SKIP3. Found cell_type_mapper {version}; expected {VERSION}. {INSTALL}", file=sys.stderr)
            return 3
        import h5py
        from anndata.io import read_elem
        from cell_type_mapper.cli.from_specified_markers import FromSpecifiedMarkersRunner
    except (ImportError, OSError, importlib.metadata.PackageNotFoundError) as missing:
        print(f"SKIP3. Cannot load the supported Allen runtime: {missing}. {INSTALL}", file=sys.stderr)
        return 3

    config = json.loads(request.read_text(encoding="utf-8"))
    cells = query_ids(config["query_path"], h5py, read_elem)
    FromSpecifiedMarkersRunner(args=[], input_data=config).run()
    audit = reconcile(cells, Path(config["csv_result_path"]))
    audit["packages"] = {pkg: importlib.metadata.version(pkg) for pkg in
                         ("cell_type_mapper", "anndata", "h5py", "numpy", "scipy", "argschema")}
    Path("query-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        status = main(Path(sys.argv[1]))
    except Exception as error:
        # Allen may print cleanup messages after the traceback during interpreter shutdown.
        # Save the actionable exception independently of stdout/stderr ordering.
        detail = {"type": type(error).__name__, "message": str(error).strip()[:4096]}
        Path("upstream-error.json").write_text(json.dumps(detail), encoding="utf-8")
        raise
    sys.exit(status)
