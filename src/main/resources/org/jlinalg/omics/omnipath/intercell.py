#!/usr/bin/env python3
"""Replay the original OmniPath intercell join on locally captured provider tables."""
import argparse
import csv
import gzip
from importlib import metadata
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch


class RuntimeUnavailable(Exception):
    pass


def read_table(pd, path, required):
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"), [])
    if not header or len(header) != len(set(header)) or set(required) - set(header):
        raise ValueError(f"Invalid header in {path.name}. Required columns: {', '.join(required)}.")
    # Keep identifiers and opaque evidence as original strings; the client sometimes stores
    # an integer reference count or an empty value together in a single object column.
    text = {"source", "target", "uniprot", "genesymbol", "source_genesymbol", "target_genesymbol",
            "category", "parent", "database", "references", "sources", "n_references", "references_stripped"}
    return pd.read_csv(path, sep="\t", encoding="utf-8-sig", keep_default_na=False, na_values=[""],
                       dtype={key: str for key in header if key in text})


def run(args):
    if args.out.exists():
        raise ValueError("Choose a new, unused output file.")
    for package, version in (("omnipath", "1.0.12"), ("pandas", "2.2.3")):
        try:
            observed = metadata.version(package)
        except metadata.PackageNotFoundError as exc:
            raise RuntimeUnavailable(f"Install {package}=={version} into the selected Python environment.") from exc
        if observed != version:
            raise RuntimeUnavailable(f"Use {package}=={version} in the selected Python environment; found {observed}.")
    try:
        import pandas as pd
    except ImportError as exc:
        raise RuntimeUnavailable(f"Repair the pandas installation for the selected Python: {exc}") from exc
    for path in (args.interactions, args.transmitters, args.receivers):
        if not path.is_file():
            raise ValueError(f"Missing provider table: {path}")
    interactions = read_table(pd, args.interactions, ("source", "target", "is_directed"))
    roles = ("uniprot", "genesymbol", "category", "parent", "database", "source")
    transmitters = read_table(pd, args.transmitters, roles)
    receivers = read_table(pd, args.receivers, roles)
    truth = {"true": True, "false": False, "1": True, "0": False}
    directed = interactions["is_directed"].astype(str).str.strip().str.lower().map(truth)
    if directed.isna().any():
        raise ValueError("is_directed must contain true/false or 1/0 for each source interaction.")
    interactions["is_directed"] = directed.astype(bool)
    # The original package reads this option during import. Its default contacts the live server.
    with tempfile.TemporaryDirectory(prefix="omnipath-replay-", dir=args.out.parent) as temp:
        config = Path(temp) / ".config"
        config.mkdir()
        (config / "omnipathdb.ini").write_text(
            "[https://omnipathdb.org]\nlicense = None\n"
            f"cache_dir = {Path(temp) / '.cache' / 'omnipathdb'}\n"
            "autoload = False\nconvert_dtypes = True\nnum_retries = 0\ntimeout = 3\n"
            "chunk_size = 8196\nprogress_bar = False\n", encoding="utf-8")
        with patch.dict(os.environ, {"HOME": temp, "USERPROFILE": temp, "XDG_CACHE_HOME": str(Path(temp)/".cache")}):
            try:
                from omnipath import interactions as network, requests
            except ImportError as exc:
                raise RuntimeUnavailable(f"Install the dependencies of omnipath==1.0.12 in the selected Python: {exc}") from exc

            def local_roles(**kwargs):
                return {"trans": transmitters, "rec": receivers}[kwargs["causality"]]

            with patch.object(network.AllInteractions, "get", return_value=interactions), patch.object(requests.Intercell, "get", side_effect=local_roles):
                result = network.import_intercell_network(
                    transmitter_params={"categories":"ligand"}, receiver_params={"categories":"receptor"})
        if result.empty:
            raise ValueError("The supplied interaction and role tables yielded no intercell network.")
        staged = Path(temp) / "intercell.tsv"
        result.to_csv(staged, sep="\t", index=False, lineterminator="\n")
        # Publish only after full serialization. A concurrent invocation cannot overwrite an existing result.
        os.link(staged, args.out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("interactions", "transmitters", "receivers", "out"):
        parser.add_argument("--" + name, type=lambda value: Path(value).absolute(), required=True)
    try:
        run(parser.parse_args())
        return 0
    except RuntimeUnavailable as exc:
        print("SKIP3: " + str(exc), file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2: {type(exc).__name__}: {exc}. Check the three captured provider tables and choose a fresh output path.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
