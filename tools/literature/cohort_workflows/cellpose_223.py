"""Run the upstream Cellpose 2.2.3 cyto2 API on a 2D human control image."""
import argparse
import hashlib
import os
import sys
from importlib.metadata import version
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("models", "image", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--diameter", type=float, required=True)
    parser.add_argument("--channels", default="0,0")
    args = parser.parse_args()
    if version("cellpose") != "2.2.3":
        parser.error("Use a dedicated Python environment containing Cellpose 2.2.3.")
    if args.out.exists():
        parser.error("Choose a fresh destination.")
    weights = (args.models / "cyto2torch_0").resolve()
    if hashlib.sha256(weights.read_bytes()).hexdigest() != "0c2ff54f8cf38aeccceb119b72ae82285bbda2efb15cc493dde43de917d95d81":
        parser.error("Restore the pinned cyto2torch_0 checkpoint.")
    os.environ["CELLPOSE_LOCAL_MODELS_PATH"] = str(weights.parent)

    def offline(event, values):
        if event in ("socket.connect", "socket.getaddrinfo"):
            raise RuntimeError("Restore all dependencies before running the offline control.")

    sys.addaudithook(offline)
    from cellpose import models
    import tifffile
    import torch

    torch.set_num_threads(1)
    net = models.CellposeModel(gpu=False, model_type="cyto2", net_avg=False)
    loaded = net.pretrained_model
    if isinstance(loaded, (list, tuple)):
        loaded, = loaded
    if Path(loaded).resolve() != weights:
        raise ValueError("Unexpected cyto2 checkpoint.")
    mask, _, _ = net.eval(tifffile.imread(str(args.image)), channels=list(map(int, args.channels.split(","))),
                          diameter=args.diameter, net_avg=False, normalize=True,
                          flow_threshold=0.4, cellprob_threshold=0, min_size=15)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(str(args.out), mask, photometric="minisblack", metadata=None)


if __name__ == "__main__":
    main()
