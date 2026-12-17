"""Compare Java registration with the pinned 1.0.0 pipeline helpers on geometric TIFFs."""
import argparse
import contextlib
import csv
import hashlib
import importlib.metadata as md
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import zipfile

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import cv2 as cv
import numpy as np
import tifffile as tif
import microaligner as ma
from microaligner.__main__ import do_feature_reg, transform_and_save_zplanes, warp_and_save_pages
from microaligner.shared_modules.utils import read_and_max_project_pages, set_number_of_dask_workers

WHEEL = "microaligner-1.0.0-py3-none-any.whl"
WHEEL_SHA = "d86c34711f6bd9edaae2a29c0526d3ba06f0eb758ed5b58b740aaa0975b1c24a"
SHAPE = (480, 576)
SHIFTS = [(0, 0), (12, -8), (-6, 6)]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def release(source):
    wheel = source/WHEEL
    if sha(wheel) != WHEEL_SHA or md.version("microaligner") != "1.0.0":
        raise ValueError("Restore the original 1.0.0 wheel and environment")
    digest = hashlib.sha256()
    with zipfile.ZipFile(wheel) as z:
        for name in sorted(n for n in z.namelist() if n.startswith("microaligner/") and n.endswith(".py")):
            path = name.split("/", 1)[1]
            data = z.read(name)
            if data != (Path(ma.__file__).parent/path).read_bytes():
                raise ValueError(f"Changed upstream source {name}")
            digest.update(path.encode()+bytes([0])+data)
    return digest.hexdigest()


def fixture(work, mono):
    rng = np.random.default_rng(21)
    h, w = SHAPE
    guide = np.zeros(SHAPE, np.uint8)
    for i in range(180):
        x, y = int(rng.integers(25,w-25)), int(rng.integers(25,h-25))
        tone = int(rng.integers(80,250))
        cv.rectangle(guide,(x,y),(x+i%13+4,y+i%15+5),tone,-1)
        cv.circle(guide,(x+6,y-5),i%7+3,tone//2,-1)
    guide = cv.GaussianBlur(guide,(3,3),0.8)
    other = np.zeros(SHAPE, np.uint8)
    for i in range(12):
        cv.line(other,(35,50+27*i),(w-50,75+28*i),95+i*10,4)
    base = guide[None] if mono else np.stack([other,guide]).astype(np.uint16)*251
    inputs = []
    for i,(dx,dy) in enumerate(SHIFTS[:2 if mono else 3],1):
        stack = np.stack([cv.warpAffine(page,np.float64([[1,0,dx],[0,1,dy]]),(w,h)) for page in base])
        name = work/f"tile {i}.tif"
        tif.imwrite(name,stack[0] if mono else stack,photometric="minisblack",
                    metadata={"axes":"YX" if mono else "CYX"})
        inputs.append(name)
    (work/"input.tsv").write_text("cycle\tfile\n"+"".join(f"{i}\t{p.name}\n" for i,p in enumerate(inputs,1)))
    return inputs


def reference(work, inputs, channel, both):
    # Independent call path through MicroAligner's file-based registration and page writers.
    cv.setNumThreads(1)
    cv.setRNGSeed(0)
    set_number_of_dask_workers(1)
    channels = range(channel)
    paths = {i:{c:{0:p} for c in channels} for i,p in enumerate(inputs,1)}
    pages = {i:{c:{0:c} for c in channels} for i in paths}
    dataset = SimpleNamespace(ref_channel_ids={i:channel-1 for i in paths}, tiff_pages=pages, img_paths=paths)
    matrices, _ = do_feature_reg(dataset,1,3,3,1000,SHAPE,False,True)
    engine, warper = ma.OptFlowRegistrator(), ma.Warper()
    engine.num_pyr_lvl, engine.use_full_res_img = 3, True
    images, flows = [], {}
    for i in paths:
        dtype = tif.imread(inputs[i-1]).dtype
        mm = np.memmap(work/f"geom{i}.bin", mode="w+", dtype=dtype, shape=(1,channel,1,*SHAPE))
        for c in channels:
            transform_and_save_zplanes(mm,c,SHAPE,matrices[i],paths[i][c],pages[i][c],1)
        if both:
            transformed = work/f"features{i}.tif"
            tif.imwrite(transformed,mm[0,:,0],photometric="minisblack",metadata={"axes":"CYX"})
            plane = read_and_max_project_pages({0:transformed},{0:channel-1})
            if i == 1:
                previous = plane
            else:
                engine.ref_img, engine.mov_img = previous, plane
                flows[i] = engine.register()
                warper.image, warper.flow = plane, flows[i]
                previous = warper.warp()
                for c in channels:
                    warp_and_save_pages(mm,c,warper,flows[i],{0:transformed},{0:c})
        images.append(np.array(mm[0,:,0]))
        del mm
    return matrices, flows, images


def invoke(args, work, mode, channel, name="result", expected=0, config="input.tsv"):
    cmd = [args.java,"-jar",str(args.jar),"microaligner","register","--cycles",config,
           "--reference-channel",str(channel),"--mode",mode,"--python",sys.executable,
           "--out",name,"--no-config","--no-log"]
    proc = subprocess.run(cmd,cwd=work,capture_output=True,text=True,timeout=240)
    dest = work/name
    if proc.returncode!=expected or json.loads((dest/"analysis-status.json").read_text())["exit_code"]!=expected:
        raise ValueError(proc.stdout+proc.stderr)
    if expected:
        tag = {2:"FAIL2",3:"SKIP3"}[expected]
        if tag not in proc.stderr or tag not in (dest/"WARNINGS.md").read_text() or list(dest.glob("aligned-*")):
            raise ValueError("Missing error message or unexpected partial image")
    return dest


def check(args, root, both):
    mode = "both" if both else "feature"
    work = root/mode
    work.mkdir()
    paths = fixture(work, not both)
    channel = 2 if both else 1
    with (work/"reference.log").open("w") as log, contextlib.redirect_stdout(log):
        matrices, flows, images = reference(work,paths,channel,both)
    dest = invoke(args,work,mode,channel)
    with (dest/"alignment.tsv").open() as stream:
        records = list(csv.DictReader(stream,delimiter="\t"))
    if len(records)!=len(images):
        raise ValueError("Unexpected cycle count")
    pixels, values, errors = 0, 0, []
    for i,(image,record) in enumerate(zip(images,records),1):
        coeffs = np.array([float(record[k]) for k in ("a00","a01","a02","a10","a11","a12")])
        np.testing.assert_array_equal(coeffs,matrices[i].ravel())
        if int(record["cycle"])!=i:
            raise ValueError("Cycle order changed")
        result = tif.imread(dest/f"aligned-{i}.tif")
        if result.dtype!=image.dtype or result.shape!=(image.shape if both else SHAPE):
            raise ValueError("Shape or dtype mismatch")
        result = result.reshape(image.shape)
        np.testing.assert_array_equal(result,image)
        pixels += result.size
        if i in flows:
            np.testing.assert_array_equal(np.load(dest/f"flow-{i}.npy",allow_pickle=False),flows[i])
            values += flows[i].size
        if i>1:
            raw = tif.imread(paths[i-1]).reshape(image.shape)
            before = np.abs(raw.astype(float)-images[0]).mean(axis=(1,2))
            after = np.abs(result.astype(float)-images[0]).mean(axis=(1,2))
            if not np.all(after < before*0.25):
                raise ValueError("Known displacement was not corrected on every channel")
            errors.append([round(float(r),8) for r in after/before])
    if both:
        invoke(args,work,mode,channel,"missing",3,"absent.tsv")
        invoke(args,work,mode,3,"wrong-index",2)
        tif.imwrite(paths[-1],np.zeros_like(images[-1]),photometric="minisblack",metadata={"axes":"CYX"})
        invoke(args,work,mode,channel,"blank",2)
        tif.imwrite(paths[-1],images[-1][:,:,:-1],photometric="minisblack",metadata={"axes":"CYX"})
        invoke(args,work,mode,channel,"shape",2)
        tif.imwrite(paths[-1],images[-1],photometric="minisblack",metadata={"axes":"CYX"},
                    extratags=[(274,"H",1,3,False)])
        invoke(args,work,mode,channel,"orientation",2)
    return dict(cycles=len(images),channels=channel,dtype=str(images[0].dtype),identical_pixels=pixels,
                identical_flow_values=values,identical_coefficients=6*len(images),after_before_mae_ratio=errors)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--java",default="java")
    p.add_argument("--jar",type=lambda path:Path(path).resolve(),required=True)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    src = release(args.source)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as td:
        root = Path(td).resolve()
        report = dict(jar_sha256=sha(args.jar),package="microaligner",version=md.version("microaligner"),
                      wheel_sha256=WHEEL_SHA,source_sha256=src,
                      comparison=dict(both=check(args,root,True),feature=check(args,root,False)),
                      controls=dict(missing="SKIP3",wrong_channel="FAIL2",constant_channel="FAIL2",
                                    orientation="FAIL2",shape="FAIL2"))
    args.out.write_text(json.dumps(report,sort_keys=True,indent=2,allow_nan=False)+"\n",encoding="utf-8")
