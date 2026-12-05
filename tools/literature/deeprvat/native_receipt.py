"""Collect the two qualified DeepRVAT native controls and verify the original sample/gene axes."""
import argparse
import json
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small", required=True, type=Path)
    parser.add_argument("--full", required=True, type=Path)
    parser.add_argument("--control-root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    cases = {key: json.loads(path.read_bytes()) for key, path in
             (("standalone_prepare_first32", args.small), ("full_author_simulation", args.full))}
    for key, case in cases.items():
        small = key == "standalone_prepare_first32"
        root = args.control_root
        bundle = root / ("packaged-prepare/results/native-inputs" if small else "final-run/packaged-full/results/native-inputs")
        parent = ["reference-small", "reference-small-individual"] if small else ["direct-full", "direct-full-individual"]
        for axis in ("samples.tsv", "genes.tsv"):
            with (bundle/axis).open(encoding="utf-8") as f:
                original_axis = f.read().splitlines()
            for ref in parent:
                with (root/ref/axis).open(encoding="utf-8") as f:
                    if original_axis != f.read().splitlines():
                        raise ValueError("Independent ordered axis differs: " + key + " " + ref + " " + axis)
        case["input_axes_confirmed_against_both_original_groupings"] = True
        dimensions = case["measured_inputs"]
        if (dimensions["samples"],dimensions["genes"],dimensions["batches"]) != ((32,269,5) if small else (1000,269,65)):
            raise ValueError("Incomplete original simulated cohort")
    field_names = ("status", "source_commit", "jar_sha256", "archive_sha256", "torch_state_dict_values_sha256",
                   "checked_model_tensors", "reversed_checkpoints", "original_model_counts_per_reported_repeat", "rtol", "atol")
    fields = {}
    for key in field_names:
        values = [case.pop(key) for case in cases.values()]
        if values[0] != values[1]:
            raise ValueError("Reference metadata differ: " + key)
        fields[key] = values[0]
    result = {**fields, "model_doi":"10.5281/zenodo.12772611", "original_software":"DeepRVAT 1.0.0",
              "data_scope":"Authors' simulated demonstration with real pretrained weights. Controlled study participants were not scored.",
              "comparison":"Original and Java repeat channels and ensemble means were compared in their source sample and gene order. "
                           "The complete demonstration uses the original independently written Zarr scores in each grouping. "
                           "The smaller source-prepared control also reruns all thirty original torch modules.",
              "cases":cases}
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

if __name__ == "__main__":
    main()
