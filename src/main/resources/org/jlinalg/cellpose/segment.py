# SPDX-License-Identifier: GPL-3.0-or-later
"""Run one two-dimensional CPU Cellpose inference with explicit local weights."""
import argparse
import hashlib
import json
import math
import os
import sys
import tempfile
from pathlib import Path


class Unavailable(Exception):
    """A required local analysis prerequisite is unavailable."""


# SHA-256 of the original checkpoints served by www.cellpose.org/models.
WEIGHTS = {
    "nuclei": (
        "89ca45e4a45048d5010d29621466b1274b91b3dcb9714dce9f9e90a9a8671303",
        "a7c78792b01beef3a92cbc1b115612657b6792a130f289ceb05f0327fdfc35b5",
        "bd31578433c8c0f9e98c2e6a13b8f4c01098e1c0cc62bbc0451ff8d01029bff7",
        "585098e62f26a932b610684b0b493b5bbff0d108df3cbe52b177704f3b9ff54b"),
    "cyto": (
        "6a852487b98a3ad91e4e86c969cac520aaac13c609288aad8bd01d4cf76370c6",
        "e4e23f10a3d2785eac34b9103c8366fb83894000555a2f851906073bd07e8505",
        "b06d1586c5039dd659d1d9537c3af5feacf57db4c361fa2d51ca0062de189859",
        "a7659d1a7f382911c97887a395f5f2fd4e49405b9fe9ad74a4103af50e049547"),
    "cyto2": (
        "0c2ff54f8cf38aeccceb119b72ae82285bbda2efb15cc493dde43de917d95d81",
        "0aa6fc73b9472c6e7caea05407b2ab37761e27d237d102d65ca8a7e64ffb68f8",
        "ad03aa41194e263d2f9e8e428bda32f4bb941475d7ecc2a8a853130cd3bff6ea",
        "25ed2196938b9284ea42159ed67612aff77604ef9539ec27a9307fe1c1018365"),
    "cyto3": ("2dc3087a8abd7da46d1ab0ddd5824639933cc3ff63b382af3fa1939a392db93c",),
}


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def read_image(path, np, tifffile):
    if path.suffix.lower() in (".tif", ".tiff"):
        with tifffile.TiffFile(path) as tif:
            series = tif.series[0]
            if len(tif.series) != 1 or series.axes not in ("YX", "YXS", "YXC"):
                raise ValueError("Supply one 2D plane or channel-last image. Export the intended plane from stacks or multi-series files.")
            image = series.asarray()
    elif path.suffix.lower() == ".png":
        from PIL import Image
        with Image.open(path) as source:
            if source.mode not in ("L", "I;16", "I", "RGB") or getattr(source, "n_frames", 1) != 1:
                raise ValueError("Supply one grayscale or RGB PNG.")
            image = np.asarray(source)
    else:
        raise ValueError("Supply a single-plane TIFF or PNG image.")
    if image.ndim not in (2, 3) or (image.ndim == 3 and image.shape[-1] not in (1, 2, 3)):
        raise ValueError("Supply a single grayscale plane or an image with up to three trailing channels.")
    if min(image.shape[:2]) < 4 or image.dtype.kind not in "uif" or not np.isfinite(image).all():
        raise ValueError("Supply a finite numeric image at least four pixels across in each dimension.")
    return image


def paths_and_digests(args, ensemble):
    first = args.weights.resolve()
    files = [first]
    if ensemble:
        if not first.name.endswith("_0"):
            raise ValueError("Use the official first model filename ending in _0 for a four-network ensemble.")
        files.extend(first.with_name(first.name[:-1] + str(i)) for i in (1, 2, 3))
    result = []
    for index, path in enumerate(files):
        if not path.is_file():
            raise Unavailable("Restore the requested local model checkpoint: " + str(path))
        actual = digest(path)
        if args.model != "custom" and actual != WEIGHTS[args.model][index]:
            raise ValueError("Wrong checkpoint for " + args.model + ". Restore the published model or select custom for a trained checkpoint.")
        result.append(actual)
    return files, result


def custom_model(path, directory, models, torch):
    # Upstream 2.0 and 3.0 open PyTorch pickles. Decode untrusted custom files
    # with the tensor-only reader, then pass a newly serialized state to stock.
    import inspect
    if "weights_only" not in inspect.signature(torch.load).parameters:
        raise Unavailable("Custom checkpoints require PyTorch with a weights_only loader.")
    state = torch.load(str(path), map_location="cpu", weights_only=True)
    template = models.CellposeModel(gpu=False, pretrained_model=False).net.state_dict()
    if not isinstance(state, dict) or set(state) != set(template):
        raise ValueError("Custom checkpoint keys do not match this release's two-channel Cellpose network.")
    for key, target in template.items():
        param = state[key]
        if not torch.is_tensor(param) or param.shape != target.shape:
            raise ValueError("Invalid Cellpose checkpoint tensor: " + key)
    trusted = Path(directory) / "custom_state"
    torch.save(dict(state), str(trusted))
    return trusted


def execute(args):
    for p in (args.image, args.weights):
        if not p.is_file():
            raise Unavailable("Restore the local input file: " + str(p))
    if not args.out.is_dir() or any((args.out / name).exists() for name in ("masks.tif", "runtime.json")):
        raise ValueError("Use an existing staging directory without prior masks.tif or runtime.json.")
    if not math.isfinite(args.diameter) or args.diameter <= 0:
        raise ValueError("Set a finite positive expected diameter, measured in pixels.")
    if args.threads < 1 or args.min_size < 0 or not math.isfinite(args.flow_threshold) or not math.isfinite(args.cellprob_threshold):
        raise ValueError("Check thread count, minimum area and finite thresholds.")
    channels = tuple(int(x) for x in args.channels.split(","))
    if len(channels) != 2 or any(c < 0 or c > 3 for c in channels):
        raise ValueError("Supply two channel codes from 0 to 3, such as 0,0.")
    os.environ["OMP_NUM_THREADS"] = str(args.threads)
    os.environ["MKL_NUM_THREADS"] = str(args.threads)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    def offline(event, values):
        if event in ("socket.connect", "socket.getaddrinfo"):
            raise Unavailable("This operation is offline. Restore local package dependencies and checkpoint files.")
    sys.addaudithook(offline)
    try:
        from importlib.metadata import version, PackageNotFoundError
        try:
            release = version("cellpose")
        except PackageNotFoundError as e:
            raise Unavailable("Use a Python environment containing Cellpose 2.0 or 3.0.") from e
        major = int(release.split(".")[0])
        if args.expected_version and args.expected_version != release:
            raise Unavailable("Select a Python environment with Cellpose " + args.expected_version + ". Found " + release)
        if major not in (2, 3) or (args.expected_major and major != args.expected_major):
            raise Unavailable("Select an installed Cellpose 2.x/3.x Python matching the requested major. Found " + release)
        from cellpose import models
        import numpy as np
        import torch
        import tifffile
    except (ImportError, OSError) as e:
        raise Unavailable("Restore the CPU Cellpose Python environment and dependencies: " + str(e)) from e
    if args.model == "cyto3" and major == 2:
        raise ValueError("The cyto3 checkpoint requires Cellpose 3.x.")
    ensemble = (major == 2 and args.model != "custom") if args.net_avg == "auto" else args.net_avg == "true"
    if ensemble and (major != 2 or args.model == "custom"):
        raise ValueError("Four-network averaging requires a named 2.x model.")
    if args.net_avg == "auto" and major == 2 and release not in ("2.0", "2.0.0"):
        raise Unavailable("For a different 2.x patch, specify --net-avg true or false according to its documented behavior.")
    files, hashes = paths_and_digests(args, ensemble)
    image_digest = digest(args.image)
    image = read_image(args.image, np, tifffile)
    count = image.shape[2] if image.ndim == 3 else 1
    if max(channels) > count:
        raise ValueError("A selected channel is absent from the input image.")
    torch.set_num_threads(args.threads)
    with tempfile.TemporaryDirectory(prefix="cellpose-", dir=args.out) as temp:
        model_args = dict(gpu=False)
        evaluation = dict(channels=list(channels), diameter=args.diameter,
                          channel_axis=-1 if image.ndim == 3 else None,
                          normalize=args.normalize == "true", flow_threshold=args.flow_threshold,
                          cellprob_threshold=args.cellprob_threshold, min_size=args.min_size, do_3D=False)
        if major == 2:
            model_args["net_avg"] = ensemble
            evaluation["net_avg"] = ensemble
        if args.model == "custom":
            checkpoint = custom_model(files[0], temp, models, torch)
            model = models.CellposeModel(pretrained_model=str(checkpoint), **model_args)
        else:
            # A named model and a filename can have different training diameters
            # even when their weights are identical (3.0 nuclei is 17 vs 30).
            from unittest.mock import patch
            def local_model_path(name, index=0, *unused):
                if name != args.model or not 0 <= index < len(files):
                    raise ValueError("Original model requested an unexpected checkpoint.")
                return str(files[index])
            with patch.object(models, "model_path", local_model_path):
                model = models.CellposeModel(model_type=args.model, **model_args)
        mask, _, _ = model.eval(image, **evaluation)
        mask = np.asarray(mask)
        if mask.shape != image.shape[:2] or mask.dtype.kind not in "iu" or mask.min() < 0 or mask.max() > 2147483647:
            raise ValueError("Original Cellpose returned an invalid or mismatched instance-label plane.")
        labels = np.unique(mask)
        instances = int(np.count_nonzero(labels))
        raw = mask.astype("<u2" if mask.max() <= 65535 else "<u4")
        output = Path(temp) / "masks.tif"
        tifffile.imwrite(str(output), raw, photometric="minisblack", metadata=None)
        if not np.array_equal(tifffile.imread(str(output)), mask):
            raise ValueError("Could not verify the written label TIFF.")
        if image_digest != digest(args.image) or hashes != [digest(p) for p in files]:
            raise ValueError("An input changed during segmentation. Restore stable inputs and retry.")
        info = dict(cellpose_version=release, torch_version=str(torch.__version__),
                    device="CPU", api="cellpose.models.CellposeModel.eval", model=args.model,
                    weights_sha256=hashes[0], checkpoints_sha256=hashes, net_avg=ensemble,
                    model_training_diameter=float(model.diam_mean),
                    image_sha256=image_digest, image_shape=list(image.shape), image_dtype=str(image.dtype),
                    channels=list(channels), diameter=args.diameter, normalize=args.normalize == "true",
                    flow_threshold=args.flow_threshold, cellprob_threshold=args.cellprob_threshold,
                    min_size=args.min_size, threads=args.threads, width=mask.shape[1], height=mask.shape[0],
                    object_count=instances, foreground_pixels=int(np.count_nonzero(mask)),
                    max_label=int(mask.max()), mask_sha256=digest(output),
                    warnings=[] if instances else ["Original Cellpose returned zero objects. Check the channels, model and diameter."])
        report = Path(temp) / "runtime.json"
        report.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        output.replace(args.out / "masks.tif")
        report.replace(args.out / "runtime.json")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("image", "out", "weights"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--model", required=True, choices=tuple(WEIGHTS) + ("custom",))
    p.add_argument("--diameter", required=True, type=float)
    p.add_argument("--channels", default="0,0")
    p.add_argument("--flow-threshold", type=float, default=0.4)
    p.add_argument("--cellprob-threshold", type=float, default=0)
    p.add_argument("--min-size", type=int, default=15)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--expected-major", type=int, choices=(2, 3))
    p.add_argument("--expected-version")
    p.add_argument("--net-avg", choices=("auto", "true", "false"), default="auto")
    p.add_argument("--normalize", choices=("true", "false"), default="true")
    try:
        execute(p.parse_args())
    except Unavailable as e:
        print("SKIP3. " + str(e), file=sys.stderr)
        return 3
    except Exception as e:
        print("FAIL2. " + str(e), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
