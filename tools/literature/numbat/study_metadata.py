"""Read categorical observation metadata from open author H5AD files using HTTP ranges.

Run on the authorized host. The private payload is restricted to three unlabelled
categorical code vectors and their dictionaries per dataset. No cell IDs,
expression values, inferred clone labels or graph edges are downloaded as data.
"""
import argparse
import collections
import json
from pathlib import Path

import fsspec
import h5py
import requests


BASE = "https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_NatGen_Kastriti_Maksimov/"
FILES = {"all": "Human_adult_adrenal_all_cell_types", "cortex": "Human_adult_cortex_mesenchyme"}
DONOR = "Female 64 years"


def extract(stage):
    result = {}
    store = stage / "private"
    store.mkdir(exist_ok=True)
    for key, name in FILES.items():
        url = BASE + name + ".h5ad"
        response = requests.get(url, headers={"Range": "bytes=0-127"}, timeout=45)
        response.raise_for_status()
        assert response.status_code == 206 and response.content.startswith(b"\x89HDF")
        item = {"url": url, "source_bytes": int(response.headers["Content-Range"].split("/")[-1]),
                "etag": response.headers.get("etag"), "last_modified": response.headers.get("Last-Modified")}
        with fsspec.open(url, "rb", block_size=524288) as reader, h5py.File(reader, "r") as src:
            obs = src["obs"]
            dictionary = {}
            data = {}
            for column in ["Sample", "Adrenocortical"] + (["FocusedCentral"] if key == "cortex" else []):
                dictionary[column] = list(obs[column]["categories"].asstr()[:])
                values = obs[column]["codes"][:]
                data[column] = values
                (store / (key + "-" + column + ".codes")).write_bytes(values.tobytes())
            (store / (key + "-categories.json")).write_text(json.dumps(dictionary, sort_keys=True))
            item["rows"] = len(data["Sample"])
            item["obs_columns"] = sorted(obs.keys())
            item["matrix_members"] = list(src)
            item["matrix_layers"] = list(src["layers"])
            item["clone_metadata_present"] = any("clon" in column.lower() for column in obs)
            mask = data["Sample"] == dictionary["Sample"].index(DONOR)
            item["selected_donor_rows"] = int(mask.sum())
            for column in dictionary:
                if column == "Sample":
                    continue
                counts = collections.Counter(map(int, data[column][mask]))
                item[column] = {name: counts[i] for i, name in enumerate(dictionary[column])}
                if counts[-1]:
                    item[column]["missing_code"] = counts[-1]
            item["donor_categories"] = len(dictionary["Sample"])
        result[key] = item
    return {"status": "PASS", "datasets": result, "scope": "Source categorical metadata for the donor in Supplementary Figure 31. Barcode and clone-call fields were not required for cluster sizes."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    args = parser.parse_args()
    report = extract(args.stage)
    (args.stage / "STUDY-ATLAS.json").write_text(json.dumps(report, indent=2) + "\n")
