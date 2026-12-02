# SPDX-License-Identifier: GPL-3.0-or-later
"""Run original StarDist on study-prepared images in the current transaction directory."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import traceback
import zipfile
from importlib import metadata

MODELS = {
    "2D_versatile_he": "f1696ef0631bd7e1c0e5c0d3017e2b4c6a95e284c6aab9c22fc2f08317817b28",
    "2D_versatile_fluo": "4ad678d0758eed6e55625f1b5ae30771e59adb79f1239e09b9772eac8846c3dd",
    "3D_demo": "ea05831eb5acc8a2fd31eaa23f4460a196a9af53b14f40affb9d80885f699f90",
}
OUT = Path("candidate")
NOTICE = Path("notice.txt")


class Unavailable(Exception):
    pass


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dependencies(edition):
    if edition:
        overlay = Path(sys.prefix) / "omicsmatic-wrappers" / edition
        if overlay.is_dir():
            sys.path.insert(0, str(overlay))
    try:
        pins = {"stardist":"0.9.1", "csbdeep":"0.8.2", "keras":"3.5.0", "tensorflow-cpu":"2.16.2"}
        if edition:
            pins["bin2cell"] = edition
        for name, expected in pins.items():
            if metadata.version(name) != expected:
                raise Unavailable(f"Require {name} {expected}, found {metadata.version(name)}")
        from stardist.models import StarDist3D
        if edition:
            import bin2cell
        return pins
    except (ImportError, OSError, metadata.PackageNotFoundError) as exc:
        raise Unavailable(f"Upstream dependency could not load: {exc}") from exc


def named_model(args, name):
    root = args.models or Path(sys.prefix) / "omicsmatic-models"
    archive = root / ("python_" + name + ".zip")
    if not archive.is_file():
        raise Unavailable(f"Missing upstream weights: {archive}")
    if digest(archive) != MODELS[name]:
        raise ValueError(f"SHA-256 mismatch for {archive}")
    # Reproduce the cache layout of CSBDeep 0.8.2 / Keras 3.5 for offline loading.
    kind = "StarDist3D" if name == "3D_demo" else "StarDist2D"
    target = Path(os.environ["KERAS_HOME"]) / "models" / kind / name
    target.mkdir(parents=True)
    shutil.copyfile(archive, target / (name + ".zip"))
    with zipfile.ZipFile(archive) as zipped:
        for entry in ("config.json", "thresholds.json", "weights_best.h5"):
            with zipped.open(entry) as source, (target / entry).open("xb") as dest:
                shutil.copyfileobj(source, dest)
    return target


def counts_table(values):
    import numpy as np
    identifiers, sizes = np.unique(values, return_counts=True)
    with (OUT/"objects.tsv").open("w") as f:
        f.write("object_id\tpixels_or_voxels\n")
        for label, size in zip(identifiers, sizes):
            if label:
                f.write(f"{label}\t{size}\n")
    return int(np.count_nonzero(identifiers)), int(sizes[identifiers!=0].sum())


def segment_plane(a, info):
    import bin2cell as b2c
    from scipy.sparse import load_npz
    name = "2D_versatile_fluo" if a.profile == "lung-gex" else "2D_versatile_he"
    path = named_model(a, name)
    defaults = json.loads((path/"thresholds.json").read_text())
    prob = a.probability if a.probability is not None else (0.01 if a.profile == "adrenal-he" else 0.1)
    nms = a.nms if a.nms is not None else (None if a.profile == "adrenal-he" else 0.1)
    kwargs = {"prob_thresh":prob}
    if nms is not None:
        kwargs["nms_thresh"] = nms
    if a.block_size <= a.overlap + 2*a.context:
        raise ValueError("block-size must exceed overlap plus twice the context")
    output = OUT/"labels.npz"
    try:
        b2c.stardist(str(a.image), str(output), stardist_model=name, block_size=a.block_size,
                     min_overlap=a.overlap, context=a.context, **kwargs)
    except AssertionError as exc:
        raise ValueError("Check image dimensions and tile geometry. Set --block-size no larger than the shorter image dimension and greater than --overlap plus twice --context. Use a network-grid multiple.") from exc
    mask = load_npz(output)
    objects, pixels = counts_table(mask.data)
    info.update(model=name, model_sha256=MODELS[name], axes="YX", shape=list(mask.shape),
                objects=objects, foreground_pixels=pixels, probability=prob, nms=defaults["nms"] if nms is None else nms,
                nms_source="model default" if nms is None else "explicit",
                block_size=a.block_size, overlap=a.overlap, context=a.context)
    spacing = 0.5 if a.profile=="adrenal-he" else 0.38
    return f"The source profile expects an image prepared at {spacing} microns per pixel. Confirm its scale before counting nuclei. The sparse label matrix is in input-image row and column coordinates. HD bin assignment requires the image-to-bin transformation."


def volume_image(path):
    import numpy as np
    import tifffile
    from csbdeep.utils import normalize
    x = tifffile.imread(path)
    if x.ndim!=3 or not np.isfinite(x).all():
        raise ValueError(f"Expected a finite single-channel ZYX TIFF: {path}")
    return normalize(x,1,99.8)


def segment_volume(a, info):
    import tifffile
    import numpy as np
    from stardist.models import StarDist3D
    if a.model_dir:
        folder = a.model_dir
        if not folder.is_dir():
            raise Unavailable(f"Custom 3D model directory unavailable: {folder}")
        if not (folder/"config.json").is_file() or not any(folder.glob("*.h5")):
            raise Unavailable("Supply a trained StarDist 3D folder containing config.json and HDF5 weights")
        info["model_files_sha256"] = {p.name:digest(p) for p in sorted(folder.iterdir()) if p.is_file() and p.suffix in (".json",".h5")}
        note = "The custom 3D model was applied to the supplied ZYX image. Confirm the image contrast and voxel spacing match the training dataset."
    else:
        folder = named_model(a, "3D_demo")
        info["model_sha256"] = MODELS["3D_demo"]
        note = "The upstream demonstration model was explicitly selected. Repeating the study inference requires its fitted model and study-prepared image."
    model = StarDist3D(None, name=folder.name, basedir=str(folder.parent))
    x = volume_image(a.image)
    labels, details = model.predict_instances(x, axes="ZYX", prob_thresh=a.probability, nms_thresh=a.nms)
    tifffile.imwrite(OUT/"labels.tif",labels.astype("uint32"),metadata={"axes":"ZYX"})
    np.savez_compressed(OUT/"detections.npz",points=details["points"],prob=details["prob"],dist=details["dist"])
    objects,pixels = counts_table(labels.ravel())
    info.update(model=folder.name,axes="ZYX",shape=list(labels.shape),objects=objects,foreground_voxels=pixels,
                probability=model.thresholds.prob if a.probability is None else a.probability,
                nms=model.thresholds.nms if a.nms is None else a.nms)
    return note


def fit_volume(a, info):
    import numpy as np
    import tensorflow as tf
    import tifffile
    from stardist import Rays_GoldenSpiral
    from stardist.models import StarDist3D, Config3D
    cfg = json.loads(a.config.read_text())
    required = {"rays","anisotropy","grid","patch_size","epochs","steps_per_epoch","batch_size","seed"}
    extra = {"unet_n_depth","unet_n_filter_base","validation_patches"}
    if not required <= cfg.keys() or cfg.keys() - required - extra:
        raise ValueError("Training config needs rays, anisotropy, grid, patch_size, epochs, steps_per_epoch, batch_size and seed")
    for key in ("grid","patch_size","anisotropy"):
        if len(cfg[key])!=3 or any(v<=0 for v in cfg[key]):
            raise ValueError(f"Expected three positive ZYX values for {key}")
    x, y = {"train":[], "validation":[]}, {"train":[], "validation":[]}
    seen, evidence = set(), []
    with a.pairs.open(encoding="utf-8-sig",newline="") as f:
        rows = csv.DictReader(f,delimiter="\t")
        if rows.fieldnames != ["split","image","labels"]:
            raise ValueError("Expected TSV header split, image, labels")
        for r in rows:
            split=r["split"]
            if split not in x:
                raise ValueError("Use train or validation split")
            img, lbl = [(a.pairs.parent/r[k]).resolve(strict=True) for k in ("image","labels")]
            signature=digest(img)
            if signature in seen:
                raise ValueError("Repeated training/validation image contents")
            seen.add(signature)
            arr=volume_image(img)
            mask=tifffile.imread(lbl)
            if arr.shape!=mask.shape or not np.issubdtype(mask.dtype,np.integer) or mask.min()<0 or not mask.max():
                raise ValueError("Supply matching nonnegative 3D integer instance labels with foreground")
            if any(s<p for s,p in zip(arr.shape,cfg["patch_size"])):
                raise ValueError("Training patch exceeds an input volume")
            x[split].append(arr)
            y[split].append(mask)
            evidence.append(dict(split=split,image_sha256=signature,labels_sha256=digest(lbl)))
    if not all(x.values()):
        raise ValueError("Distinct training and validation volumes are required")
    tf.keras.utils.set_random_seed(cfg["seed"])
    options=dict(axes="ZYX",n_channel_in=1,rays=Rays_GoldenSpiral(cfg["rays"],anisotropy=cfg["anisotropy"]),
                 anisotropy=tuple(cfg["anisotropy"]),grid=tuple(cfg["grid"]),train_patch_size=tuple(cfg["patch_size"]),
                 train_epochs=cfg["epochs"],train_steps_per_epoch=cfg["steps_per_epoch"],train_batch_size=cfg["batch_size"],
                 train_tensorboard=False,use_gpu=False)
    for k in ("unet_n_depth","unet_n_filter_base"):
        if k in cfg:
            options[k]=cfg[k]
    if "validation_patches" in cfg:
        options["train_n_val_patches"]=cfg["validation_patches"]
    model=StarDist3D(Config3D(**options),name="model",basedir=str(OUT))
    history=model.train(x["train"],y["train"],validation_data=(x["validation"],y["validation"]),seed=cfg["seed"])
    loss={k:[float(v) for v in vals] for k,vals in history.history.items()}
    if any(not np.isfinite(vals).all() for vals in loss.values()):
        raise ValueError("Nonfinite training or validation metric")
    (OUT/"history.json").write_text(json.dumps(loss,indent=2)+"\n")
    info.update(training_config=cfg,volumes=evidence)
    return "The fitted model is in results/model. Preserve its weights and the input preprocessing and voxel geometry when applying it. The cited thymus study did not supply its fitted model here."


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--profile",required=True)
    for key in ("image","models","model-dir","config","pairs"):
        p.add_argument("--"+key,type=Path)
    p.add_argument("--probability",type=float);p.add_argument("--nms",type=float)
    p.add_argument("--block-size",type=int,default=4096);p.add_argument("--overlap",type=int,default=128);p.add_argument("--context",type=int,default=128)
    a=p.parse_args()
    try:
        edition={"lung-he":"0.3.2","lung-gex":"0.3.2","adrenal-he":"0.3.0"}.get(a.profile)
        info=dict(profile=a.profile,versions=dependencies(edition))
        OUT.mkdir()
        note=segment_plane(a,info) if edition else fit_volume(a,info) if a.profile=="train-volume" else segment_volume(a,info)
        if info.get("objects") == 0:
            note+=" No objects were detected. Check contrast, image/channel and probability threshold."
        (OUT/"summary.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
        NOTICE.write_text(note+"\n")
        return 0
    except Unavailable as e:
        NOTICE.write_text(str(e)+"\n")
        return 3
    except Exception as e:
        traceback.print_exc()
        NOTICE.write_text(f"{type(e).__name__}: {e}\n")
        return 2


if __name__=="__main__":
    raise SystemExit(main())
