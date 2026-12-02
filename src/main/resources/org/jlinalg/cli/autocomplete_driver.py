"""Fit the archived AutoComplete model and export its numeric parameters."""
import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import shutil
import struct
import sys
from tempfile import TemporaryDirectory

SOURCE = {"dataset.py":"6e8372d16034b2eb9b1e87d1910e4159fdd15474fd3f19ad8d00eae79fbc6fa4","requirements.txt":"110b315142c9e5a5d429dee8274266b74dc5d22b81b2bf2089fa41e0cd41c679","fit.py":"82a715ef640570aaa070f186b4c783b50166c53060c238f7b80fc4c71a4a372f","ac.py":"b78832f546c19d57f1f9bfed1431ef263ea55f46a83fe39ec9e1d822ec1d78e1"}


def prepare(source, dest, id_name):
    ids = set()
    with source.open(encoding="utf-8-sig", newline="") as inp, dest.open("w", encoding="utf8", newline="") as out:
        reader = csv.reader(inp, strict=True)
        writer = csv.writer(out)
        header = next(reader, [])
        if len(header) < 2 or any(not c.strip() for c in header) or len(set(header)) != len(header) or id_name not in header:
            raise ValueError("CSV requires unique named traits and the specified ID column")
        id_pos = header.index(id_name)
        writer.writerow(header)
        for index, row in enumerate(reader):
            if len(row) != len(header) or any("\n" in c or "\r" in c for c in row + header):
                raise ValueError("Invalid width or multiline value at data row %d" % (index + 1))
            key = row[id_pos]
            if not key.strip() or key in ids:
                raise ValueError("Empty or duplicate participant ID at data row %d" % (index + 1))
            ids.add(key)
            for j, cell in enumerate(row):
                if j != id_pos and cell != "" and not math.isfinite(float(cell)):
                    raise ValueError("Trait %s contains a nonfinite value at data row %d" % (header[j], index + 1))
            row[id_pos] = str(index)
            writer.writerow(row)
    if not ids:
        raise ValueError("Input contains no participants")
    return header, len(ids)


def restore(target, raw, dest, id_name, expected_order):
    with target.open(encoding="utf-8-sig", newline="") as a, raw.open(encoding="utf8", newline="") as b, dest.open("w", encoding="utf8", newline="") as out:
        orig, pred = csv.reader(a), csv.reader(b)
        header, produced = next(orig), next(pred)
        if produced != [id_name] + expected_order:
            raise ValueError("Upstream output trait order changed")
        cols = [produced.index(c) for c in header]
        writer = csv.writer(out)
        writer.writerow(header)
        filled = 0
        for idx, row in enumerate(orig):
            result = next(pred, [])
            if len(result) != len(header) or result[0] != str(idx):
                raise ValueError("Upstream output participant order changed")
            for j, k in enumerate(cols):
                if k == 0:
                    continue
                val = float(result[k])
                if not math.isfinite(val):
                    raise ValueError("Nonfinite prediction for " + header[j])
                if row[j] == "":
                    row[j] = result[k]
                    filled += 1
                elif not math.isclose(float(row[j]), val, rel_tol=2e-14, abs_tol=1e-14):
                    raise ValueError("Upstream changed an observed value for " + header[j])
            writer.writerow(row)
        if next(pred, None) is not None:
            raise ValueError("Upstream returned extra participants")
    return filled


def export_model(dest, state):
    from torch import nn
    import numpy as np
    stats = state["train_stats"]
    layers = list(state["model"].net)
    with dest.open("wb") as out:
        out.write(b"OMAC0001")
        names = state["feature_ord"]
        out.write(struct.pack(">iii", len(names), state["CONT_BINARY_SPLIT"], (len(layers) + 1) // 2))
        for name, mean, std in zip(names, stats["mean"], stats["std"]):
            if not math.isfinite(mean) or not math.isfinite(std) or std <= 0:
                raise ValueError("Undefined training mean or variance for " + name)
            label = name.encode("utf8")
            out.write(struct.pack(">i", len(label)) + label + struct.pack(">dd", mean, std))
        for i, layer in enumerate(layers):
            if i % 2:
                if not isinstance(layer, nn.LeakyReLU) or layer.negative_slope != 0.01:
                    raise ValueError("Unexpected source activation")
                continue
            if not isinstance(layer, nn.Linear):
                raise ValueError("Unexpected source layer")
            out.write(struct.pack(">ii", layer.in_features, layer.out_features))
            for tensor in (layer.weight, layer.bias):
                arr = tensor.detach().cpu().numpy()
                if not np.isfinite(arr).all():
                    raise ValueError("Nonfinite fitted parameters")
                out.write(arr.astype(">f4").tobytes())


def fit(cfg, source, work):
    staged = work / "results"
    staged.mkdir()
    train = Path(cfg["input"])
    target = Path(cfg.get("target", cfg["input"]))
    id_name = cfg["id-column"]
    fit_csv = work / "fit.csv"
    pred_csv = work / "target.csv"
    header, n = prepare(train, fit_csv, id_name)
    if train == target:
        pred_csv, nt = fit_csv, n
    else:
        target_header, nt = prepare(target, pred_csv, id_name)
        if set(header) != set(target_header):
            raise ValueError("Fit and target trait names differ")
    fraction = float(cfg["train-fraction"])
    if int((len(header) - 1) * float(cfg["encoding-ratio"])) < 1:
        raise ValueError("Encoding ratio produces an empty bottleneck for the selected traits")
    if not 0 < int(n * fraction) < n:
        raise ValueError("Training and validation splits must both contain participants")
    info = {"fit_rows": n, "target_rows": nt, "draws": []}
    for index in range(int(cfg["imputations"])):
        seed = int(cfg["seed"]) + index
        draw = staged / ("draw-%03d" % (index + 1))
        draw.mkdir()
        model = work / "checkpoint.pth"
        dest = work / "predicted"
        flags = ["--bootstrap"] if cfg["bootstrap"] == "true" else []
        sys.argv = [str(source / "fit.py"), fit_csv.as_posix(), "--impute_data_file", pred_csv.as_posix(), "--save_imputed",
                    "--save_model_path", model.as_posix(), "--output", dest.as_posix(), "--id_name", id_name,
                    "--device", "cpu:0", "--seed", str(seed), "--epochs", cfg["epochs"], "--batch_size", cfg["batch-size"],
                    "--lr", cfg["learning-rate"], "--momentum", cfg["momentum"], "--val_split", cfg["train-fraction"],
                    "--depth", cfg["depth"], "--encoding_ratio", cfg["encoding-ratio"], "--copymask_amount", cfg["copy-mask"],
                    "--num_torch_threads", cfg["threads"], *flags]
        state = runpy.run_path(str(source / "fit.py"), run_name="__main__")
        history = Path(str(model) + ".json")
        def bad_loss(value):
            raise ValueError("Nonfinite loss in upstream fit: " + value)
        history_data = json.loads(history.read_text(), parse_constant=bad_loss)
        export_model(draw / "model.omac", state)
        result = Path(str(dest) + "_seed" + str(seed) + ("_bootstrap" if flags else ""))
        filled = restore(target, result, draw / "imputed.csv", id_name, state["feature_ord"])
        info["draws"].append(dict(seed=seed, bootstrap=bool(flags), filled=filled, epochs=len(history_data["val"]),
                                  continuous=state["contin_features"].tolist(), binary=state["binary_features"].tolist()))
        shutil.move(str(history), str(draw / "training-loss.json"))
        model.unlink()
        result.unlink()
        del state
    (staged / "fit.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf8")
    return staged


def main():
    cfg = json.loads(Path(sys.argv[1]).read_text(encoding="utf8"))
    source = Path(cfg["runtime"]) / "source"
    try:
        from importlib.metadata import version
        if sys.version_info[:3] != (3, 9, 13) or any(version(p) != v for p, v in
                {"torch": "1.8.1", "numpy": "1.20.3", "pandas": "1.2.4"}.items()):
            raise ValueError("Expected Python 3.9.13, PyTorch 1.8.1, pandas 1.2.4 and NumPy 1.20.3")
        import torch
        import pandas
        for name, expected in SOURCE.items():
            if hashlib.sha256((source / name).read_bytes()).hexdigest() != expected:
                raise ValueError("Archived source differs: " + name)
    except (OSError, ImportError, ValueError) as exc:
        print("DEPENDENCY UNAVAILABLE:", exc, flush=True)
        return 3
    sys.path.insert(0, str(source))
    with TemporaryDirectory(dir=".", prefix="fit-") as tmp:
        ready = fit(cfg, source, Path(tmp).resolve())
        ready.rename("results")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
