#!/usr/bin/env python3
"""Replay P018 registered masks with SciPy/NumPy and the normal Java CLI.

Use MAT files from the 12 animals with unique Matchfile.mat or matchcells.mat
entries. Name local copies by animal, e.g. L013.mat. Never merge across animals.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
from PIL import Image
from scipy.io import loadmat


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def matrix(mask):
    if mask.ndim != 2 or not np.all(mask == mask.astype(np.uint16)):
        raise ValueError("Expected a two-dimensional nonnegative label raster")
    return mask.astype(np.int64)


def independent(a, b):
    """Derive ordered candidate rows using a dense contingency table per direction."""
    nc = int(b.max()) + 1
    table = np.bincount((a*nc + b).ravel(), minlength=(int(a.max()) + 1)*nc).reshape(-1, nc)
    sizes = table.sum(axis=1)
    sizes2 = table.sum(axis=0)
    scans = []
    for i in np.flatnonzero(sizes)[1:]:
        j = table[i].argmax()
        score = table[i,j]/max(sizes[i],sizes2[j]) if j else 0.
        scans.append((int(i), int(j), int(table[i,j]), float(score)))
    return scans


def choose(orders, threshold):
    one, two = set(), set()
    matches = []
    for rev, scan in enumerate(orders):
        for i, j, _, score in scan:
            if not j or score < threshold:
                continue
            u,v = (j,i) if rev else (i,j)
            if u not in one and v not in two:
                one.add(u)
                two.add(v)
                matches.append((u,v))
    return matches


def invoke(jar, directory, mode, controls=None):
    dest = directory / mode
    cmd = ["java","-jar",jar,"roimatchpub","match","--sessions",directory/"sessions.tsv",
           "--transform",mode,"--threshold","0.5","--out",dest,"--no-log","--no-config"]
    if controls:
        cmd.extend(["--controls",controls])
    proc = subprocess.run(cmd,capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout + proc.stderr)
    if (dest/"accepted.tsv").exists():
        raise ValueError("Auto-matching promoted a candidate without review")
    return dest


def check_case(jar, path, folder):
    directory = folder / path.stem
    directory.mkdir()
    data = loadmat(path,simplify_cells=True)["roiMatchData"]
    pre,post = data["rois"]
    a,b = [matrix(r["roiMapRegistered"]) for r in (pre,post)]
    for k, v in [("pre",a),("post",b)]:
        Image.fromarray(v.astype(np.uint16)).save(directory / (k+".png"))
    (directory/"sessions.tsv").write_text("session\tmask\npre\tpre.png\npost\tpost.png\n",encoding="utf-8")
    scans = [independent(a,b),independent(b,a)]
    expected = choose(scans,0.5)
    dest = invoke(jar,directory,"registered")
    measured = read_tsv(dest/"overlaps.tsv")
    calculated = [(src,i,j,n,frac) for src,scan in zip(["pre","post"],scans) for i,j,n,frac in scan]
    if len(measured) != len(calculated):
        raise ValueError(f"{path.stem} incomplete overlaps")
    for r,(src,i,j,n,frac) in zip(measured,calculated):
        if (r["from"],int(r["roi"]),int(r["mode"]),int(r["mode_pixels"]),float(r["overlap"])) != (src,i,j,n,frac):
            raise ValueError(f"{path.stem} overlap mismatch {src}/{i}")
    obs = read_tsv(dest/"candidates.tsv")
    if expected != [(int(r["roi_pre"]),int(r["roi_post"])) for r in obs]:
        raise ValueError(f"{path.stem} candidate order differs")
    pairs = np.atleast_2d(data["allSessionMapping"])
    if pairs.shape[1] != 2:
        raise ValueError(f"{path.stem} unexpected session columns")
    stored = {tuple(map(int,row)) for row in pairs}
    saved = np.atleast_2d(data["mapping"])
    initial = {tuple(map(int,row)) for row in saved if all(row)}
    return dict(animal=path.stem, source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                control_pairs=len(post["trans"]["fixed_out"]), directed_overlaps=len(measured),
                half_overlap_candidates=len(expected), saved_unique_mapping_pairs=len(initial),
                saved_all_session_pairs=len(stored), shared_with_saved=len(set(expected) & stored),
                saved_pairs_outside_half_cutoff=len(stored-set(expected)))

def check_alignment(jar, path, matched, out):
    # Load only coordinates and validity flags. Suite2p indexes begin at zero.
    from scipy.ndimage import map_coordinates
    data = loadmat(matched,simplify_cells=True)["roiMatchData"]
    fixed, other = data["rois"]
    fall = loadmat(path,variable_names=["iscell","stat","ops"],simplify_cells=True)
    raw = np.zeros_like(fall["ops"]["meanImg"],dtype=np.uint16)
    ids = np.flatnonzero(fall["iscell"][:,0]==1)
    if len(ids) != other["cellCount"]:
        raise ValueError("Moving cell count differs")
    for label, k in enumerate(ids,1):
        roi = fall["stat"][k]
        raw[roi["ypix"],roi["xpix"]] = label
    base = matrix(fixed["roiMapRegistered"])
    registered = matrix(other["roiMapRegistered"])
    directory = out / "L013-raw"
    directory.mkdir()
    for k, v in [("pre",base),("post",raw)]:
        Image.fromarray(v.astype(np.uint16)).save(directory/(k+".png"))
    (directory/"sessions.tsv").write_text("session\tmask\npre\tpre.png\npost\tpost.png\n",encoding="utf-8")
    moving = other["trans"]["moving_out"]
    fixed = other["trans"]["fixed_out"]
    controls = directory/"points.tsv"
    with controls.open("w",encoding="utf-8") as f:
        f.write("session\tmoving_x\tmoving_y\tfixed_x\tfixed_y\n")
        for values in np.column_stack((moving,fixed)):
            f.write("post\t"+"\t".join(format(x,".17g") for x in values)+"\n")
    measured = {}
    yy,xx = np.indices(base.shape)
    grid = np.vstack((xx.ravel()+1,yy.ravel()+1,np.ones(xx.size)))
    for kind in ["affine","projective"]:
        result = invoke(jar,directory,kind,controls)
        rec = read_tsv(result/"transforms.tsv")[1]
        H = np.array([[float(rec[f"h{i}{j}"]) for j in range(1,4)] for i in range(1,4)])
        if kind == "affine":
            coef = np.linalg.lstsq(np.column_stack((moving,np.ones(len(moving)))),fixed,rcond=None)[0]
            np.testing.assert_allclose(H[:2],coef.T,rtol=1e-10,atol=1e-10)
        else:
            # Independently solve the normalized inverse pixel map.
            def norm(x):
                mean = x.mean(axis=0)
                k = 2**0.5/np.linalg.norm(x-mean,axis=1).mean()
                return np.vstack((np.column_stack((k*np.eye(2),-k*mean)),[0,0,1]))
            A,B = norm(fixed),norm(moving)
            x = np.column_stack((fixed,np.ones(len(fixed)))) @ A.T
            y = np.column_stack((moving,np.ones(len(moving)))) @ B.T
            z = np.zeros_like(x)
            design = np.vstack((np.hstack((x,z,-x*y[:,0:1])),np.hstack((z,x,-x*y[:,1:2]))))
            beta = np.linalg.lstsq(design[:,:8],-design[:,8],rcond=None)[0]
            h = np.linalg.inv(np.linalg.solve(B,np.append(beta,1).reshape(3,3) @ A))
            np.testing.assert_allclose(H,h/h[2,2],rtol=1e-9,atol=1e-9)
        src = np.linalg.solve(H,grid)
        i = np.floor(src[[1,0]]/src[2]-0.5)
        warped = map_coordinates(raw,i,order=0,mode="constant",cval=0).reshape(base.shape)
        with Image.open(result/"labels-2.png") as labels:
            np.testing.assert_array_equal(np.asarray(labels),warped)
        scan = [independent(base,warped),independent(warped,base)]
        expected = choose(scan,0.5)
        obs = read_tsv(result/"candidates.tsv")
        if expected != [(int(r["roi_pre"]),int(r["roi_post"])) for r in obs]:
            raise ValueError(f"Candidate mismatch in {kind} registration")
        measured[kind] = dict(rms_pixels=float(rec["rms_pixels"]),candidate_count=len(expected),
                              pixel_count=int(warped.size), different_from_deposited=int(np.sum(registered != warped)),
                              foreground_union=int(np.sum((registered>0) | (warped>0))))
    return measured


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--sessions",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--fall",type=Path,help="Optional unregistered L013 D6 Fall.mat")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    paths = sorted(args.sessions.glob("L[0-9][0-9][0-9].mat"))
    if len(paths) != 12:
        raise ValueError("Expect twelve uniquely named P018 session pairs")
    cases = [check_case(args.jar,p,args.out) for p in paths]
    total = {k:sum(r[k] for r in cases) for k in cases[0] if k not in ("animal","source_sha256")}
    result = dict(animals=cases, total=total, threshold=0.5, note="Independent threshold sensitivity. Manual identity review is separate.")
    if args.fall:
        result["moving_mask"] = check_alignment(args.jar,args.fall,args.sessions/"L013.mat",args.out)
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(total))


if __name__ == "__main__":
    main()
