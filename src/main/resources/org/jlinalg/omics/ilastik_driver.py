"""Run the original ilastik pixel classifier and validate its HDF5 export."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

try:
    import h5py
    import numpy as np
except ImportError as error:
    print("The ilastik runtime is missing a required library. " + str(error), file=sys.stderr)
    sys.exit(3)


def text(value):
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def axes(dataset):
    tags = dataset.attrs.get("axistags")
    if tags is None:
        return None
    return "".join(a["key"] for a in json.loads(text(tags))["axes"])


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            result.update(block)
    return result.hexdigest()


def read_map(path):
    entries = {}
    if path:
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if reader.fieldnames != ["lane", "image", "dataset"]:
                raise ValueError("Training map requires lane, image and dataset columns.")
            for row in reader:
                key = row["lane"]
                if not re.fullmatch(r"lane[0-9]+", key) or key in entries or not row["image"]:
                    raise ValueError("Invalid or duplicate training lane " + str(key))
                file = (path.parent / row["image"]).resolve(strict=True)
                entries[key] = (file, row["dataset"])
    return entries


def split_path(value, base):
    # An ilastik filePath can include the dataset after the HDF5 filename.
    match = re.match(r"^(.*?\.(?:h5|hdf5|ilp))(/.*)$", value, re.I)
    filename, dataset = match.groups() if match else (value, "")
    return (base / filename).resolve(), dataset


def qualify_project(project, original, mapping, retrain):
    training = {}
    with h5py.File(str(project), "r+") as f:
        if text(f["workflowName"][()]) != "Pixel Classification":
            raise ValueError("Supply a trained or annotated Pixel Classification .ilp project.")
        pc = f["PixelClassification"]
        labels = [text(x) for x in pc["LabelNames"][()]]
        if len(labels) < 2 or len(set(labels)) != len(labels):
            raise ValueError("Require at least two distinct class names.")
        if not retrain and ("ClassifierForests" not in pc or len(pc["ClassifierForests"]) == 0):
            raise ValueError("No stored pixel classifier. Use retrain with an annotated project and its training images.")
        if retrain and ("LabelSets" not in pc or len(pc["LabelSets"]) == 0):
            raise ValueError("Retraining requires saved pixel annotations.")
        lanes = f["Input Data/infos"]
        if set(mapping) - set(lanes):
            raise ValueError("Training map names absent project lanes.")
        for lane, role in lanes.items():
            raw = role["Raw Data"]
            if text(raw["location"][()]) != "FileSystem":
                if lane in mapping:
                    raise ValueError("A map entry cannot replace an embedded training lane.")
                continue
            file, internal = mapping.get(lane, split_path(text(raw["filePath"][()]), original.parent))
            if not file.is_file():
                if retrain or lane in mapping:
                    raise ValueError("Missing training image for " + lane + ". Restore it or supply --training-map.")
                continue
            if internal:
                with h5py.File(str(file), "r") as image:
                    if not isinstance(image[internal], h5py.Dataset):
                        raise ValueError("Training map requires an HDF5 dataset.")
                internal = "/" + internal.lstrip("/")
            if "__class__" in raw and text(raw["__class__"][()])=="RelativeFilesystemDatasetInfo":
                del raw["__class__"]
                raw.create_dataset("__class__", data=np.bytes_("FilesystemDatasetInfo"))
            del raw["filePath"]
            raw.create_dataset("filePath", data=np.bytes_(str(file) + internal))
            if retrain:
                if file not in training:
                    training[file] = digest(file)
    return labels, training


def blocks(shape, itemsize):
    step = list(shape)
    while int(np.prod(step, dtype=object)) * itemsize > 16 * 1024 * 1024:
        i = max(range(len(step)), key=lambda k: step[k])
        step[i] = (step[i] + 1) // 2
    for starts in itertools.product(*(range(0, n, s) for n, s in zip(shape, step))):
        yield tuple(slice(i, min(i + s, n)) for i, s, n in zip(starts, step, shape))


def inspect_output(path, labels, source, expected):
    with h5py.File(str(path), "r") as f:
        d = f["exported_data"]
        order = axes(d)
        if not order or len(order) != d.ndim or len(set(order)) != len(order) or not {"x","y","c"} <= set(order):
            raise ValueError("Unexpected output axes.")
        dimensions = dict(zip(order, d.shape))
        if min(d.shape) < 1 or dimensions["c"] != (1 if source == "labels" else len(labels)):
            raise ValueError("Output shape differs from the project's class count.")
        if expected:
            for key in set(expected) | set(order):
                if key != "c" and dimensions.get(key, 1) != expected.get(key, 1):
                    raise ValueError("Output axis " + key + " differs from the input.")
        axis = order.index("c")
        shape = list(d.shape)
        shape.pop(axis)
        for selection in blocks(shape, d.dtype.itemsize * dimensions["c"]):
            indices = list(selection)
            indices.insert(axis, slice(None))
            data = d[tuple(indices)]
            if source == "probabilities":
                if (data.dtype.kind != "f" or not np.isfinite(data).all() or data.min() < 0 or data.max() > 1
                        or not np.allclose(data.sum(axis=axis), 1, atol=2e-5, rtol=0)):
                    raise ValueError("Invalid class probabilities.")
            elif source == "probabilities-u16":
                if data.dtype != np.uint16 or np.any(np.abs(data.sum(axis=axis,dtype=np.int64)-65535) > len(labels)):
                    raise ValueError("Invalid 16-bit probability export.")
            elif data.dtype.kind not in "ui" or data.min() < 1 or data.max() > len(labels):
                raise ValueError("Invalid integer class label.")
        return dict(axes=order, shape=list(d.shape), dtype=str(d.dtype), classes=labels)


def main():
    parser = argparse.ArgumentParser()
    for name in ("home", "project", "image", "training-map"):
        parser.add_argument("--"+name, type=Path, required=name!="training-map")
    parser.add_argument("--method", choices=("predict","retrain"), required=True)
    parser.add_argument("--export", choices=("probabilities","probabilities-u16","labels"), required=True)
    parser.add_argument("--dataset")
    args = parser.parse_args()
    try:
        launcher = args.home / "run_ilastik.sh"
        version = subprocess.run([str(launcher), "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True, timeout=120)
        if version.returncode or "1.4.0" not in version.stdout.split():
            raise OSError("Require the original ilastik 1.4.0 distribution.")
    except (OSError, subprocess.SubprocessError) as e:
        print(e, file=sys.stderr)
        return 3
    work = Path.cwd()
    dest = work / "candidate"
    dest.mkdir()
    project = dest / "trained.ilp" if args.method=="retrain" else work / "input.ilp"
    shutil.copyfile(str(args.project), str(project))
    labels, training = qualify_project(project, args.project, read_map(args.training_map), args.method=="retrain")
    filename = str(args.image)
    expected = None
    if args.image.suffix.lower() in (".h5",".hdf5"):
        if not args.dataset:
            raise ValueError("Specify the input HDF5 dataset with --dataset.")
        with h5py.File(filename, "r") as f:
            d = f[args.dataset]
            order = axes(d)
            if order:
                expected = dict(zip(order, d.shape))
        filename += "/" + args.dataset.lstrip("/")
    elif args.dataset:
        raise ValueError("--dataset applies to HDF5 images.")
    output = dest / "prediction.h5"
    low, high = (1, len(labels)) if args.export=="labels" else (0, 1)
    out_high = 65535 if args.export=="probabilities-u16" else high
    dtype = "float32" if args.export=="probabilities" else "uint16"
    command = [str(launcher), "--headless", "--project="+str(project),
               "--export_source="+("Simple Segmentation" if args.export=="labels" else "Probabilities"),
               "--export_dtype="+dtype, "--pipeline_result_drange=("+str(low)+","+str(high)+")",
               "--export_drange=("+str(low)+","+str(out_high)+")",
               "--output_format=hdf5", "--output_filename_format="+str(output), "--output_internal_path=exported_data"]
    if args.method=="retrain":
        # Headless ilastik opens projects read-only by default. This is our private copy.
        command.extend(["--readonly=false","--retrain"])
    upstream = subprocess.run(command+[filename])
    if upstream.returncode:
        with h5py.File(str(args.project),"r") as original:
            edition = text(original["ilastikVersion"][()]) if "ilastikVersion" in original else "unknown"
        raise ValueError("Original ilastik 1.4.0 failed on a project saved by "+edition+
                         ". Inspect the upstream traceback in runtime.log. Check the training images and axis order. For an older project, use its author release to verify or re-export it.")
    result = inspect_output(output, labels, args.export, expected)
    if args.method=="retrain":
        with h5py.File(str(project), "r") as f:
            if not len(f["PixelClassification/ClassifierForests"]):
                raise ValueError("Retraining did not save a classifier.")
        for file, original in training.items():
            if digest(file) != original:
                raise ValueError("A training image changed during fitting.")
        result["training_image_sha256"] = {str(file): value for file, value in training.items()}
    result.update(ilastik_version="1.4.0", method=args.method, export=args.export)
    (dest / "prediction.json").write_text(json.dumps(result, indent=2)+"\n")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:
        Path("failure.txt").write_text(str(error)+"\n")
        print("ilastik operation failed. " + str(error), file=sys.stderr)
        sys.exit(2)
