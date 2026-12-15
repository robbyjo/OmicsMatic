"""Compare the OpenCV adapter with upstream calls on numerical grids, landmarks and ordinary photographs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

import cv2
import numpy as np


PHOTO_URL = ("https://raw.githubusercontent.com/opencv/opencv/71d3237a093b60a27601c20e9ee6c3e52154e8b1/"
             "samples/data/fruits.jpg")
PHOTO_SHA = "9c031d80a1c52da5eca790db896baffec6a7e52bf786cdb7bbfca5c7f880e6a1"


def check(value, message):
    if not value:
        raise ValueError(message)


def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def controls(data, cuts, lower, upper, contours):
    output = np.zeros_like(data)
    if contours:
        for cut in cuts[:2]:
            binary = cv2.inRange(data, cut+1, 255)
            shapes, _ = cv2.findContours(binary, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
            for shape in shapes:
                if lower < cv2.contourArea(shape) < upper:
                    cv2.fillPoly(output, [shape], 255)
    else:
        low = cv2.inRange(data, cuts[0]+1, 255)
        n, labels, stats, _ = cv2.connectedComponentsWithStats(low, connectivity=8)
        for j in range(1,n):
            area = stats[j, cv2.CC_STAT_AREA]
            if lower <= area < upper:
                output[labels == j] = 255
            elif area >= upper:
                # Direct control uses the full-frame masks produced by the paper's script.
                roi = np.where(labels == j, data, 0).astype(np.uint8)
                second = cv2.inRange(roi, cuts[1]+1, 255)
                count, lab, info, _ = cv2.connectedComponentsWithStats(second, connectivity=8)
                for k in range(1,count):
                    if lower <= info[k,cv2.CC_STAT_AREA] < upper:
                        output[lab == k] = 255
    return output


def forward_tps(source, target, query):
    def basis(left, right):
        square = np.sum((left[:,None,:]-right[None,:,:])**2, axis=2)
        result = np.zeros_like(square)
        valid = square > 0
        result[valid] = square[valid] * np.log(square[valid])
        return result
    n = len(source)
    p = np.column_stack((np.ones(n), source))
    system = np.block([[basis(source,source), p], [p.T, np.zeros((3,3))]])
    fit = np.linalg.solve(system, np.vstack((target, np.zeros((3,2)))))
    return np.column_stack((basis(query, source), np.ones(len(query)), query)) @ fit


def published_functions(out, source_dir):
    # The optional check runs only the two digest-pinned static image functions.
    # Their GUI normally supplies numeric attributes and displays results at the end.
    import ast
    import os
    from types import SimpleNamespace
    sources = [
        ("vesicle_coloc_overlap_v2_1.py","threshold_and_contours",
         "5bb4ed39993eb343cd9af3adafc8b048df3693eb2fb194dee2620d696c7019a3"),
        ("vesicle_transfer_triangulation_v10_1.py","threshold_and_components",
         "0240a591f35eb37af1a60885587fba4c60866ec21dcfa72739f848d9246c6a6e"),
    ]
    functions = []
    for filename, name, digest in sources:
        matches = list(source_dir.rglob(filename))
        check(len(matches) == 1, f"Provide the unmodified tagged {filename} in --author-source")
        file = matches[0]
        code = file.read_bytes()
        check(hashlib.sha256(code).hexdigest() == digest, f"Unexpected digest for {filename}")
        nodes = [n for n in ast.walk(ast.parse(code)) if isinstance(n,ast.FunctionDef) and n.name == name]
        check(len(nodes) == 1, "Expected one uniquely named author function")
        scope = {"cv2":cv2,"np":np,"os":os,"csv":csv}
        exec(compile(ast.Module(nodes, type_ignores=[]),str(file),"exec"),scope)
        functions.append(scope[name])
    directory = out/"author-results"
    directory.mkdir()
    app = SimpleNamespace(contour_area_min=30, contour_area_max=4096, contour_width=1, contour_image_paths=set(),
                          component_area_min=30, component_area_max=4096, component_image_paths={}, csv_paths={},
                          log_status=lambda *args,**kwargs: None, show_cv2_image=lambda *args,**kwargs: None)
    counts = {}
    target = tsv(out/"centroids-original"/"centroids.tsv")
    for channel,image_name,levels in [("A","blue.png",(64,128,192)),("B","red.png",(80,140,200))]:
        path = str(out/image_name)
        orig = functions[0](app,path,(0,255,0),str(directory),*levels,return_mask=True,display=False,save=False)
        observed = cv2.imread(str(out/"overlap-original"/(channel.lower()+"-mask.png")),0)
        check(np.array_equal(orig,observed),"Published contour mask differs for channel "+channel)
        functions[1](app,path,(0,255,0),str(directory),*levels,short_tag=channel)
        drawn = cv2.imread(str(directory/(channel+"_components.png")),cv2.IMREAD_COLOR)
        comp = cv2.imread(str(out/"centroids-original"/(channel.lower()+"-mask.png")),0)
        check(np.array_equal(np.any(drawn!=0,axis=2),comp>0),"Published component mask differs for channel "+channel)
        with (directory/(channel+"_points.csv")).open() as f:
            old = [(float(r["x"]),float(r["y"])) for r in csv.DictReader(f)]
        new = [(float(r["x"]),float(r["y"])) for r in target if r["channel"]==channel]
        check(len(old)==len(new) and np.allclose(sorted(old),sorted(new),atol=1e-10,rtol=0),
              "Published component coordinates differ for channel "+channel)
        counts[channel]=len(new)
    return dict(two_contour_masks_identical=True,two_component_masks_identical=True,
                matching_author_centroids=counts,source_version="Isom-Lab v1.0.3")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--jar", type=Path)
    target.add_argument("--worker", type=Path, help="Check the unpackaged resource during development")
    parser.add_argument("--image", type=Path, help="Optional original OpenCV fruits.jpg")
    parser.add_argument("--out", type=Path, required=True, help="New directory")
    parser.add_argument("--author-source", type=Path, help="Check pinned P038 static functions from the v1.0.3 source tree")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if args.image is None:
        photo = out/"fruits.jpg"
        with urllib.request.urlopen(PHOTO_URL, timeout=60) as remote:
            photo.write_bytes(remote.read())
    else:
        photo = args.image
    check(hashlib.sha256(photo.read_bytes()).hexdigest() == PHOTO_SHA, "Unexpected upstream sample photograph")
    def run(name, operation, parameters):
        destination = out/name
        options = {k:str(v) for k,v in parameters.items()}
        if args.jar:
            cmd = ["java","-jar",str(args.jar), "opencv-image",operation,"--python",sys.executable,
                   "--expected-version",cv2.__version__,"--out",str(destination),"--no-config","--no-log"]
            for key,value in options.items():
                cmd.extend(["--"+key,value])
        else:
            destination.mkdir()
            request = destination/"request.json"
            request.write_text(json.dumps(dict(options,operation=operation,out=str(destination))))
            cmd = [sys.executable,"-I","-B",str(args.worker),str(request)]
        subprocess.run(cmd, check=True)
        return destination
    grid = np.array([[1.,3.,9.],[2.,4.,10.]])
    grid_path = out/"grid.tsv"
    np.savetxt(grid_path, grid, delimiter="\t")
    results = dict(opencv=cv2.__version__,numpy=np.__version__,image_sha256=PHOTO_SHA,resize={})
    for mode,flag in [("nearest",cv2.INTER_NEAREST),("linear",cv2.INTER_LINEAR),("area",cv2.INTER_AREA),
                      ("cubic",cv2.INTER_CUBIC),("lanczos4",cv2.INTER_LANCZOS4)]:
        folder = run("grid-"+mode,"resize-original",dict(input=grid_path,rows=5,cols=7,interpolation=mode))
        observed = np.loadtxt(folder/"matrix.tsv",delimiter="\t",ndmin=2)
        expected = cv2.resize(grid,(7,5),interpolation=flag)
        check(np.array_equal(expected,observed), "Resized numeric values differ, " + mode)
        results["resize"][mode] = expected.size
    signal = np.tile([np.nan, 1., 2., 4., np.nan], (2,1))
    missing_grid = out/"domain-boundary.tsv"
    np.savetxt(missing_grid,signal,delimiter="\t")
    boundary=run("domain-boundary","resize-original",dict(input=missing_grid,rows=4,cols=9))
    actual=np.loadtxt(boundary/"matrix.tsv",delimiter="\t",ndmin=2)
    expected=cv2.resize(signal,(9,4))
    check(np.array_equal(actual,expected,equal_nan=True),"Padded-domain values or missing mask differ")
    check(np.array_equal(actual.mean(axis=0),expected.mean(axis=0),equal_nan=True),"P003 row-mean differs")
    results["p003_padding"]=dict(source_shape=list(signal.shape),target_shape=list(expected.shape),
                                input_nan=int(np.isnan(signal).sum()),output_nan=int(np.isnan(expected).sum()))
    src = np.array([[0,0],[10,0],[0,10],[10,10],[5,5]],dtype=float)
    dst = src + [2,-1]
    dst[-1] += [1.5,.5]
    query = np.vstack((src,[[1,1],[7,3],[3,8]]))
    pairs, points = out/"landmarks.tsv", out/"queries.tsv"
    def save(path, header, rows):
        with path.open("w",newline="") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
    save(pairs,["id","source_x","source_y","target_x","target_y"],
         [[i,*a,*b] for i,(a,b) in enumerate(zip(src,dst))])
    save(points,["id","x","y"],[[i,*xy] for i,xy in enumerate(query)])
    output = run("tps","tps-original",dict(input=points,landmarks=pairs))
    records=tsv(output/"points.tsv")
    check([r["id"] for r in records] == [str(i) for i in range(len(query))],"Coordinate IDs changed")
    actual=np.array([[float(r[k]) for k in ("x","y")] for r in records])
    maxerr=np.abs(actual-forward_tps(src,dst,query)).max()
    check(maxerr < 1e-4,"Independent non-affine TPS coordinate error")
    results["tps"] = dict(landmarks=len(src),points=len(query),max_coordinate_error=float(maxerr))
    photo_bgr=cv2.imread(str(photo),cv2.IMREAD_COLOR)
    a,b=photo_bgr[:,:,0],photo_bgr[:,:,2]
    first,second=out/"blue.png",out/"red.png"
    check(cv2.imwrite(str(first),a) and cv2.imwrite(str(second),b),"Could not write source channels")
    common={"input":first,"second":second,"thresholds":"64,128,192","thresholds-b":"80,140,200",
            "min-area":30,"max-area":4096}
    for op in ["overlap-original","centroids-original"]:
        contour=op=="overlap-original"
        dest=run(op,op,common)
        masks=[controls(ch,levels,30,4096,contour) for ch,levels in [(a,[64,128,192]),(b,[80,140,200])]]
        for pattern,mask in zip(["a-mask.png","b-mask.png"],masks):
            check(np.array_equal(cv2.imread(str(dest/pattern),0),mask),"Original mask differs, "+op)
        if contour:
            intersection = np.minimum(*masks)
            check(np.array_equal(cv2.imread(str(dest/"intersection.png"),0),intersection),"Intersection pixels differ")
            area,union=np.count_nonzero(intersection),np.count_nonzero(np.maximum(*masks))
            row=tsv(dest/"overlap.tsv")[0]
            check(int(row["intersection_pixels"])==area and int(row["union_pixels"])==union and
                  float(row["intersection_over_union"])==area/union,"Overlap statistics differ")
            results["overlap"]=dict(a_pixels=int(np.count_nonzero(masks[0])),b_pixels=int(np.count_nonzero(masks[1])),
                                    intersection=int(area),union=int(union),image_shape=list(a.shape))
        else:
            rows=tsv(dest/"centroids.tsv")
            counts={}
            for channel,mask in zip(("A","B"),masks):
                count, labels, _, _=cv2.connectedComponentsWithStats(mask,connectivity=8)
                counts[channel]=count-1
                selected=[r for r in rows if r["channel"] == channel]
                check([int(r["label"]) for r in selected] == list(range(1,count)), "Missing source component IDs")
                wanted=[]
                for i in range(1,count):
                    yy,xx=np.nonzero(labels==i)
                    wanted.append((len(xx),float(np.mean(xx)),float(np.mean(yy))))
                found=[(int(r["pixels"]),float(r["x"]),float(r["y"])) for r in selected]
                check(np.allclose(sorted(found),sorted(wanted),rtol=0,atol=1e-10),"Centroid or area differs")
            results["centroids"]=counts
    dest=run("opening","opening-original",{"input":first,"threshold":96,"blur-size":5,"opening-size":3,
                                           "kernel":"cross","smoothing":"gaussian"})
    binary=cv2.inRange(cv2.GaussianBlur(a,(5,5),0),97,255)
    kernel=cv2.getStructuringElement(cv2.MORPH_CROSS,(3,3))
    opened=cv2.dilate(cv2.erode(binary,kernel),kernel)
    check(np.array_equal(cv2.imread(str(dest/"opened.png"),0),opened),"Opening differs from erosion then dilation")
    results["opening"]=dict(foreground=int(np.count_nonzero(opened)),width=a.shape[1],height=a.shape[0])
    if args.author_source:
        results["published_static_functions"]=published_functions(out,args.author_source)
    if args.jar:
        results["jar_sha256"]=hashlib.sha256(args.jar.read_bytes()).hexdigest()
    (out/"comparison.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
