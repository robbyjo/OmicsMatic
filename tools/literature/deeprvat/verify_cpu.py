"""Authenticate the original publication CPU code and every model before loading it."""
import contextlib
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import sys
import zipfile

MODEL_SHA = "ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7"
CONFIG_SHA = "43e02e405fc2840f752de2efe5f3069d5dc583f3a79e096c78881c13fb350b51"
CODE = {
    "data/dense_gt.py": "15580620da1dc835615101a492df742ed1d1f126d49605b2136f92c8e9d1f678",
    "data/rare.py": "af6a7ebeb8f4cb78513ff6041123d8b5dcc6f229945155881f27305045465047",
    "deeprvat/associate.py": "ffc2efb78aa7be0ad3c9ac171ec02af8be672e95e2e2c1b52d205a4abe8e31b4",
    "deeprvat/models.py": "32cc1cbe1a03d386a72f2513a1757a878ac42dabb7a2acec8651e548c228afa0",
    "metrics.py": "6830757496301d9c457ace822d555c55ac75d4d117b42c35c7ee07c936c03300",
    "utils.py": "642be8a38ec73a9dd37ed28225d4d1248086d1c7649caf3940ad99056c5b39f4",
}


def sha(path):
    with path.open("rb") as f:
        result = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def verified_assets(assets, check_models=True):
    package = Path(importlib.util.find_spec("deeprvat").origin).parent
    if any(sha(package / name) != expected for name, expected in CODE.items()):
        raise RuntimeError("DeepRVAT code differs from the publication-reproduction release.")
    archive = assets / "pretrained_models.zip"
    config = assets / "model_config.yaml"
    if sha(config) != CONFIG_SHA:
        raise RuntimeError("Restore the verified DeepRVAT release model configuration.")
    import yaml
    configuration = yaml.safe_load(config.read_text())
    if not check_models:
        return configuration, []
    if sha(archive) != MODEL_SHA:
        raise RuntimeError("Restore the original DOI 10.5281/zenodo.12772611 archive and release model configuration.")
    folder = assets / "models"
    with zipfile.ZipFile(archive) as z:
        expected = {n for n in z.namelist() if not n.endswith("/")}
        present = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
        if present != expected or any(p.is_symlink() for p in folder.rglob("*")):
            raise RuntimeError("Restore exact released checkpoints and orientation markers, including empty flags.")
        for name in expected:
            if sha(folder / name) != hashlib.sha256(z.read(name)).hexdigest():
                raise RuntimeError("Restore original checkpoint or orientation marker " + name)
    checkpoints = [str(folder / ("repeat_%d/best/bag_0.ckpt" % i)) for i in range(30)]
    if any(not Path(p).is_file() for p in checkpoints):
        raise RuntimeError("The release requires all 30 repeat checkpoints.")
    return configuration, checkpoints


def main():
    assets = Path(sys.argv[1]).resolve()
    with contextlib.redirect_stdout(sys.stderr):
        config, checkpoints = verified_assets(assets)
        import torch
        import numpy as np
        from deeprvat.deeprvat.associate import get_burden, load_models
        torch.set_num_threads(1)
        models = load_models(config, tuple(checkpoints), device=torch.device("cpu"))
        sample = {"sample": ["control"], "rare_variant_annotations": torch.zeros((1, 1, 34, 2))}
        scores, _ = get_burden(sample, models)
        if len(models) != 30 or scores.shape != (1, 1, 30) or not np.isfinite(scores).all():
            raise RuntimeError("Private original CPU smoke test failed.")
    versions = {name: importlib.metadata.version(name) for name in
                ("deeprvat", "torch", "pytorch-lightning", "torchmetrics", "numpy", "pandas", "pyarrow",
                 "dask", "h5py", "scipy", "zarr", "seak", "bgen")}
    print(json.dumps({"tag": "v1.0.0", "source_commit": "f0a2e2535e32128b67c97b48b48082e6f344a173",
                      "python": sys.version, "versions": versions, "source_sha256": CODE,
                      "model_archive_sha256": MODEL_SHA, "model_config_sha256": CONFIG_SHA,
                      "model_doi": "10.5281/zenodo.12772611", "model_license": "CC BY-NC 4.0",
                      "repeats": len(models), "unique_checkpoints": len(checkpoints),
                      "reversed": sum(Path(f + ".reverse").is_file() for f in checkpoints),
                      "source_repeats_to_model_counts": {k: len(v) for k, v in models.items()},
                      "cpu_smoke_passed": True}, indent=2))


if __name__ == "__main__":
    main()
