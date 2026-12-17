"""Compare native R021 transfers with the pinned TissueTag numerical functions."""
import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import warnings

import numpy as np
import pandas as pd
import scipy.ndimage
import skimage.draw
import skimage.io
import skimage.transform
from PIL import Image

PIN="a6f7717f65e8b0754c74a317c69a1a95a6bd70c7a72cd461943e1bbc8a594713"

def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def upstream(file):
    if sha(file)!=PIN:
        raise ValueError("Restore the exact source file listed in the guide")
    names={"generate_hires_grid","create_disk_kernel","apply_median_filter","grid_anno",
           "dist2cluster_fast","anno_transfer","calculate_axis_2p","calculate_axis_3p"}
    tree=ast.parse(file.read_text(encoding="utf8"))
    tree.body=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name in names]
    env=dict(np=np,pd=pd,scipy=scipy,skimage=skimage)
    exec(compile(tree,str(file),"exec"),env)
    assert names.issubset(env)
    return env

def fixture(work):
    y,x=np.indices((194,269))
    a=np.where(x+0.12*y<92,0,np.where(x-0.11*y<156,3,7)).astype("uint8")
    b=np.where((y<95+np.sin(x/10)*6),2,5).astype("uint8")
    a[15:22,15:22]=7
    a[73:78,72:78]=7
    b[26:31,32:37]=5
    for name,plane in zip(("a","b"),(a,b)):
        Image.fromarray(plane).save(work/(name+".tif"))
    names=[{0:"suture",3:"front",7:"zone"},{2:"upper",5:"lower"}]
    with (work/"labels.tsv").open("w",newline="") as f:
        out=csv.writer(f,delimiter="\t")
        out.writerow(["level","value","label"])
        for i,layer in enumerate(names):
            for code,name in layer.items():
                out.writerow([i,code,name])
    rng=np.random.default_rng(338)
    spots=pd.DataFrame({"spot":["spot"+str(i) for i in range(48)],"x":rng.uniform(40,415,48),
                        "y":rng.uniform(30,320,48)})
    spots.loc[len(spots)]=["outside",1000,2000]
    spots.to_csv(work/"spots.tsv",sep="\t",index=False)
    return a,b,names,spots

def reference(fn,fixture,mode):
    a,b,names,spots=fixture
    ppm=1.25
    if mode=="package":
        df=fn["grid_anno"](a,[a,b],["L0","L1"],names,15,ppm,1)
    else:
        points=fn["generate_hires_grid"](a,15,ppm).T
        df=pd.DataFrame(points/ppm,columns=["x","y"])
        for i,plane in enumerate((a,b)):
            medians=[]
            for x,y in points:
                disk=skimage.draw.disk((int(y),int(x)),15*ppm/8,shape=plane.shape)
                medians.append(int(np.median(plane[disk])))
            df["L%d_number"%i]=medians
            df["L%d"%i]=[names[i][v] for v in medians]
    for i,k in enumerate([10,1]):
        fn["dist2cluster_fast"](df,"L%d"%i,KNN=k)
    if mode=="package":
        df=fn["calculate_axis_3p"](df,"L0",["suture","front","zone"],"axis")
    else:
        df=fn["calculate_axis_2p"](df,"L1",["upper","lower"],"axis")
    df["grid"]=np.arange(len(df))
    df["x_um"]=df.x
    df["y_um"]=df.y
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FutureWarning)
        warnings.simplefilter("ignore",pd.errors.SettingWithCopyWarning)
        # SciPy 1.17.1 griddata rejects strings. Transfer the original numerical
        # label codes, then recover the published numeric-to-name interpretation.
        mapped=fn["anno_transfer"](spots,df.drop(columns=["L0","L1"]),2.2,1,plot=False,max_distance=18)
        for layer in (0,1):
            mapped["L%d"%layer]=mapped["L%d_number"%layer].map(names[layer])
    return df,mapped

def compare(ns,work):
    fn=upstream(ns.source/"tissue_tag.py")
    data=fixture(work)
    def call(mode,case,a="a.tif",expect=0):
        args=[ns.java,"-jar",ns.jar,"tissuetag","transfer","--level0",a,"--level1","b.tif",
              "--labels","labels.tsv","--spots","spots.tsv","--ppm","1.25","--spot-ppm","2.2",
              "--median",mode,"--axis","0,0,3,7" if mode=="package" else "1,2,5",
              "--max-distance-um","18","--out",case,"--no-log","--no-config"]
        proc=subprocess.run(args,cwd=work,timeout=120,capture_output=True)
        if proc.returncode!=expect:
            raise AssertionError((proc.returncode,proc.stderr.decode(errors="replace")[-600:]))
        if expect:
            assert not list((work/case).glob("*.tsv"))
            assert ("SKIP3" if expect==3 else "FAIL2") in (proc.stderr+proc.stdout).decode(errors="replace")
    call("paper","missing","missing.tif",3)
    call("unknown","invalid",expect=2)
    report={}
    grids=[]
    for mode in ("paper","package"):
        call(mode,mode)
        df,mapped=reference(fn,data,mode)
        actual=pd.read_csv(work/mode/"grid.tsv",sep="\t")
        grids.append(actual)
        projected=pd.read_csv(work/mode/"spots.tsv",sep="\t")
        assert list(projected.spot)==list(data[3].spot)
        valid=~mapped.grid.isna()
        assert int(valid.sum())>35 and not valid.iloc[-1]
        assert (projected.status=="mapped").equals(valid)
        assert projected.loc[~valid,"grid":].isna().all().all()
        cols={"grid":"grid","x_um":"x_um","y_um":"y_um","axis":"axis"}
        for layer,names in enumerate(data[2]):
            cols["value_%d"%layer]="L%d_number"%layer
            for val,name in names.items():
                cols["distance_%d_%d_um"%(layer,val)]="L2_dist_L%d_%s"%(layer,name)
        for output,expected in ((actual,df),(projected[valid],mapped[valid])):
            for key,source in cols.items():
                np.testing.assert_allclose(output[key],expected[source],rtol=1e-12,atol=1e-11,equal_nan=False)
            for i in (0,1):
                np.testing.assert_array_equal(output["label_%d"%i],expected["L%d"%i])
        exact=np.hypot(data[3].x[valid]/2.2-mapped.x_um[valid],data[3].y[valid]/2.2-mapped.y_um[valid])
        np.testing.assert_allclose(projected.nearest_um[valid],exact,atol=1e-11)
        report[mode]=dict(grid_points=len(actual),visium_spots=len(projected),matched_spots=int(valid.sum()),
            unmapped_spots=int((~valid).sum()),distance_values=int((len(actual)+valid.sum())*5),
            axis_values=int(len(actual)+valid.sum()))
    differences=sum(int((grids[0][col]!=grids[1][col]).sum()) for col in ("value_0","value_1"))
    assert differences>0
    return dict(jar_sha256=sha(ns.jar),source_sha256=PIN,results=report,
                differing_samples=differences,missing_exit=3,invalid_exit=2,
                fixture="synthetic two-level labeled TIFFs and spot coordinates")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","source","out"):
        ap.add_argument("--"+key,type=lambda path:Path(path).absolute(),required=True)
    ns=ap.parse_args()
    if not __debug__ or ns.out.exists():
        raise ValueError("Enable assertions and choose a fresh report path")
    with tempfile.TemporaryDirectory() as folder:
        result=compare(ns,Path(folder))
    with ns.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
