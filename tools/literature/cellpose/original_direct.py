# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent direct Cellpose API control using prepared original named model files."""
import argparse
import hashlib
import json
import os
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--image", type=Path, required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--diameter", type=float, required=True)
    parser.add_argument("--average", action="store_true")
    parser.add_argument("--channels", default="0,0")
    args = parser.parse_args()
    os.environ["CELLPOSE_LOCAL_MODELS_PATH"] = str(args.models.resolve())
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    from importlib.metadata import version
    from cellpose import models
    import numpy as np
    import tifffile
    import torch
    torch.set_num_threads(1)
    image = tifffile.imread(args.image)
    cv = version("cellpose")
    if cv not in ("2.0", "3.0"):
        raise ValueError("This direct benchmark is pinned to Cellpose 2.0 and 3.0.")
    evaluation = dict(diameter=args.diameter, channels=list(map(int, args.channels.split(","))))
    if cv == "2.0":
        net = models.CellposeModel(gpu=False, model_type=args.model, net_avg=args.average)
        evaluation["net_avg"] = args.average
    else:
        net = models.CellposeModel(gpu=False, model_type=args.model)
    mask, _, _ = net.eval(image, **evaluation)
    assert mask.shape == image.shape[:2]
    args.out.parent.mkdir(exist_ok=True, parents=True)
    if args.out.exists():
        raise ValueError("Use a new mask destination")
    tifffile.imwrite(str(args.out), mask.astype(np.uint16 if mask.max() <= 65535 else np.uint32),
                     photometric="minisblack", metadata=None)
    print(json.dumps(dict(version=cv, model=args.model, count=int(np.count_nonzero(np.unique(mask))),
                          foreground=int(np.count_nonzero(mask)), sha256=hashlib.sha256(args.out.read_bytes()).hexdigest())))


if __name__ == "__main__":
    main()
