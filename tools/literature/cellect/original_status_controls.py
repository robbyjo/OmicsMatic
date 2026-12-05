"""Exercise recovery for raw LDSC output reporting. Synthetic values test status handling only."""
import argparse
import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch


def load(path):
    spec = importlib.util.spec_from_file_location("cellect_bridge", path)
    bridge = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bridge)
    return bridge


def run(bridge, root, name, results):
    work = root / name
    source = work / "chr"
    target = work / "output"
    source.mkdir(parents=True)
    target.mkdir()
    args = SimpleNamespace(reference=root, runtime=root, sumstats=root / "sample.sumstats.gz")
    args.sumstats.touch()
    labels = [key for key, fields in results]
    row = {"annotations": labels, "specificity_sha256": "example", "window_kb": 100}
    (source / "run.json").write_text(json.dumps(row))
    for chrom in range(1, 23):
        for prefix, tails in (("baseline_v1.1_thin_annot/baseline.", bridge.TAILS),
                              ("1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.", (".l2.ldscore.gz",))):
            for tail in tails:
                file = root / "data/ldsc" / (prefix + str(chrom) + tail)
                file.parent.mkdir(parents=True, exist_ok=True)
                file.touch()
    original = "Name\tCoefficient\tCoefficient_std_error\tCoefficient_P_value\n" + "".join(
        "dataset__" + key + "\t" + "\t".join(values) + "\n" for key, values in results)

    def model(command, script_dir, task, env):
        (script_dir / "regression.cell_type_results.txt").write_text(original)
        (script_dir / "regression.log").write_text("Synthetic status fixture only.\n")

    with patch.object(bridge, "validate_block", return_value=(source, row, set())), patch.object(bridge, "call", model):
        info = bridge.regress(args, source, work, target, {})
    if original != (target / "original.cell_type_results.txt").read_text():
        raise AssertionError("Original fields changed.")
    return {key: info[key] for key in ("status", "reported_annotations", "unreportable_annotations", "warnings")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    bridge = load(args.bridge)
    cases = {
        "valid": [("A", ["0.2","0.02","0"]), ("B", ["0","0.01","1"])],
        "partial": [("A", ["0.2","0.02","1"]), ("B", ["nan","0.02","0.1"])],
        "unreportable": [("A", ["0.2","0","0.1"]), ("B", ["0.2","inf","0.5"]),
                         ("C", ["0.2","0.1","1.01"]), ("D", ["NA","NA","NA"])],
    }
    expected = ["completed", "completed-with-warnings", "unreportable"]
    with TemporaryDirectory() as directory:
        states = {name: run(bridge, Path(directory), name, rows) for name, rows in cases.items()}
        specfile = Path(directory) / "dup.csv"
        specfile.write_text("gene,A\nX,0.2\nX,0.3\n")
        labels, warns = bridge.specificity(specfile)
        assert labels == ["A"] and len(warns) == 1
    bridge.validate_labels(["CD40", "0", "B-2"])
    invalid_labels = ["A B", "A/B", "A" + chr(92) + "B", "A" + chr(0) + "B", "A__B"]
    for label in invalid_labels:
        try:
            bridge.validate_labels([label])
        except ValueError:
            continue
        raise AssertionError("Unsafe source label accepted.")
    assert [item["status"] for item in states.values()] == expected
    assert [item["reported_annotations"] for item in states.values()] == [2,1,0]
    with args.out.open("x") as target:
        json.dump({"technical_only": True, "raw_original_fields_preserved": True,
                   "duplicate_input_warning": True, "valid_numeric_cell_type_labels_preserved": True,
                   "invalid_label_controls_rejected":len(invalid_labels), "cases": states}, target, indent=2)
        target.write("\n")


if __name__ == "__main__":
    main()
