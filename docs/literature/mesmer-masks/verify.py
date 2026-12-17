# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic float32 model outputs, independent SciPy/skimage replay and marker measurements."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
import scipy
from scipy.ndimage import gaussian_filter
import skimage
from skimage.measure import label, regionprops
from skimage.morphology import disk, h_maxima, remove_small_holes, remove_small_objects
from skimage.segmentation import watershed, relabel_sequential
import tifffile as tif

PINS = {
    "p040.xml":"f29d120a4bc0c64762105d79ec6f3f53f79659097901d194decd3aa2069ef61b",
    "mesmer.py":"8d8927100b6d4eb24c8477fd1fb3822a2e23328c0df97fc7ea4995cf1ade1ebe",
    "deep_watershed.py":"9c0419d4d9697849646f5e039ae68500bc08080cd6f04ce66f7fde8d1c0990fe",
    "utils.py":"14a3a1d8e28fc657e7a00749dc65e3e7e4957f49e42bd2b1c45791d65d28bf5e",
    "stein.py":"f72178e107006237b052f94a55d1657198b9c071e7d83dfc97f8b3bb7da707ae",
}


def check(ok,detail):
    if not ok:
        raise ValueError(detail)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def reference(maxima, interior, height, sigma):
    peaks = h_maxima(maxima, height, footprint=disk(2))
    signal = gaussian_filter(interior, sigma)
    result = watershed(-signal, label(peaks), mask=signal > 0.2)
    result = remove_small_objects(result, max_size=14)
    filled = result.copy()
    for reg in regionprops(result):
        if reg.euler_number < 1:
            crop = filled[reg.slice]
            islands = remove_small_holes(crop == reg.label, max_size=14, connectivity=1)
            crop[islands] = reg.label
    return relabel_sequential(filled)[0]


def fixture():
    y,x = np.indices((96,128))
    planes = np.zeros((4,*x.shape),dtype=np.float32)
    for i,spread in [(0,12),(2,6)]:
        for cx,cy in [(21,22),(42,24),(85,30),(67,71),(114,75),(5,67)]:
            d = (x-cx)**2+(y-cy)**2
            planes[i] = np.maximum(planes[i],.91*np.exp(-d/18))
            planes[i+1] = np.maximum(planes[i+1],.88*np.exp(-d/(2*spread**2)))
    # This shallow peak separates the published whole-cell and nuclear height defaults.
    planes[0,55,30] = planes[2,55,30] = .085
    planes[1,50:60,25:35] = planes[3,50:60,25:35] = .8
    # An internal hole and a sub-minimum object in the unsmoothed profile.
    planes[1,19:21,20:22] = 0
    planes[2,88,30] = .95
    planes[3,87:89,29:31] = .9
    # Marker outside the threshold mask.
    planes[2,2,125] = .95
    return planes, np.stack([x+y, (3*x+7*y)%97]).astype(np.float32)


def write(path, values):
    tif.imwrite(path,values,photometric="minisblack",metadata={"axes":"CYX"})


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def verify(a,root):
    for k,v in PINS.items():
        check(digest(a.source/k)==v,"Restore pinned reference "+k)
    text = "".join(ET.parse(a.source/"p040.xml").getroot().itertext())
    check("Mesmer" in text and "0.4.1" in text,"Study reference changed")
    planes,markers = fixture()
    write(root/"input.tiff",planes)
    write(root/"markers.tiff",markers)
    (root/"panel.csv").write_text("channel,name\n1,A\n2,B\n")

    def call(dest,options=(),expected=0,file="input.tiff"):
        proc = subprocess.run([a.java,"-jar",a.jar,"mesmer-masks","segment","--input",file,
                               "--out",dest,*options],cwd=root,capture_output=True,timeout=120)
        check(proc.returncode==expected,(dest,proc.returncode,proc.stderr[-1200:]))
        out = root/dest
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected,dest)
        if expected:
            tag="FAIL2" if expected==2 else "SKIP3"
            check(tag in proc.stderr.decode(errors="replace") and tag in (out/"WARNINGS.md").read_text(),tag)
            check(not list(out.glob("*.tiff")),"Mask published despite failure")
        return out

    comparisons = []
    maximum = 0.
    for case,sigma,opts in [("default",2,[]),("sharp",0,["--sigma","0"])]:
        folder=call(case,[*opts,"--image","markers.tiff","--panel","panel.csv"])
        for i,name,height in [(0,"whole-cell",.075),(2,"nuclear",.1)]:
            mask=tif.imread(folder/(name+".tiff"))
            ref=reference(planes[i],planes[i+1],height,sigma)
            check(mask.dtype==np.uint16 and np.array_equal(mask,ref),
                  (case,name,"pixel differences",int(np.count_nonzero(mask!=ref)),mask.max(),ref.max()))
            regions=read(folder/name/"regionprops/markers.csv")
            means=read(folder/name/"intensities/markers.csv")
            props=regionprops(ref)
            check(len(props)==len(means)==len(regions)>0,"Region count")
            for obj,region,intensity in zip(props,regions,means):
                check(int(region["Object"])==int(intensity["Object"])==obj.label,"Object IDs")
                check(float(region["area"])==obj.area,"Area")
                for key in ("axis_major_length","axis_minor_length","eccentricity"):
                    check(math.isclose(float(region[key]),getattr(obj,key),abs_tol=1e-7,rel_tol=1e-8),key)
                for j,k in enumerate(("A","B")):
                    v=markers[j][ref==obj.label].mean(dtype=np.float64)
                    dif=abs(float(intensity[k])-v)
                    maximum=max(maximum,float(dif))
                    check(dif < 2e-5,(name,k,v,intensity[k]))
                    check(math.isclose(float(region["centroid-"+str(j)]),obj.centroid[j],abs_tol=1e-10),"Centroid")
            comparisons.append(dict(profile=case,compartment=name,objects=len(props),pixels=mask.size,
                                    mask_sha256=sha256(mask.astype("<u2").tobytes()).hexdigest()))
    write(root/"empty.tiff",np.zeros_like(planes))
    empty=call("empty",file="empty.tiff")
    check("Empty" in (empty/"WARNINGS.md").read_text(),"Missing empty-field warning")
    check(not tif.imread(empty/"whole-cell.tiff").any() and not tif.imread(empty/"nuclear.tiff").any(),"False objects")
    call("missing",expected=3,file="absent.tiff")
    call("invalid",["--interior","1"],2)
    write(root/"bad.tiff",planes[:2])
    call("layout",expected=2,file="bad.tiff")
    planes[3,0,0]=np.nan
    write(root/"nan.tiff",planes)
    call("nonfinite",expected=2,file="nan.tiff")
    return dict(jar_sha256=digest(a.jar),source_sha256=PINS,reference="scipy + scikit-image",
                model_inference=False,study_images=False,empty_checked=True,comparisons=comparisons,max_abs_marker_error=maximum,
                scipy=scipy.__version__,numpy=np.__version__,skimage=skimage.__version__,tifffile=tif.__version__,
                diagnostics={"missing":3,"invalid":2,"layout":2,"nonfinite":2})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key,required=True,type=lambda x: Path(x).absolute())
    args=parser.parse_args()
    check(not args.out.exists(),"Use a new report path")
    with tempfile.TemporaryDirectory(dir=args.source,prefix="mesmer-check-") as directory:
        result=verify(args,Path(directory))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print(result["comparisons"],result["max_abs_marker_error"])
