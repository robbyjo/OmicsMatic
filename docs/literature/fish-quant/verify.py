"""Check source expressions via NumPy and SciPy on synthetic data only."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf
import tifffile

PINS={
    "FQ_spots_fit_3D_v1.m":"f271c03029e55e8fb7e6cd323d8b7aa7a8180e01c8b02b3986c42aafa7129efc",
    "spot_3D_fit_v1.m":"51256488f275aa48e8051e5b36accbe040fec8960d5e15533f2486b2decbd28d",
    "fun_Gaussian_3D_v2.m":"5488e80eb24bbfc351cd0917a92f9d6d1f51b0c85815de6146462ff35629ffbb",
    "erf2.m":"3a8a8679fb59eb0a1fe1db7c4fdb6d0ce04d9537173cd283fd258872105cec67",
    "ait_centroid3d_v3.m":"e7b5233acb4638c7da18a6b3ffa27ac7289835cc0cb61444b8225967891923e7",
    "FQ_spots_moscaic_v1.m":"0fc7486337f01755a6d74770949c67ecb14477b019e9d1e6a0ec8e733f0ad087"
}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def model(folder):
    # Translate only the pinned scalar equations and elementwise products.
    # MATLAB itself is not needed for this independent SciPy fit.
    files={}
    for name,h in PINS.items():
        data=(folder/name).read_bytes()
        if hashlib.sha256(data).hexdigest()!=h:
            raise ValueError("Restore pinned "+name)
        files[name]=data.decode("latin1")
    def equations(src):
        lines=[line.split("%")[0].strip() for line in src.splitlines()]
        src="".join(lines).replace("...","").replace(".*","*").replace("^","**")
        src=re.sub(r"par_fit\((\d)\)",lambda m:"p["+str(int(m.group(1))-1)+"]",src)
        return compile(src,"pinned-voxel-equations","exec")
    kernel=equations(files["erf2.m"].split("\n",1)[1])
    g=files["fun_Gaussian_3D_v2.m"]
    block=g.split("elseif flag_function == 2")[1].split("elseif flag_function == 3")[0]
    val=equations(block+re.search(r"(?ms)^\s*F\s*=.*?;",g).group())
    def erf2(a,b,mux,sigmax):
        env=dict(a=a,b=b,mux=mux,sigmax=sigmax,erf=erf,sqrt=np.sqrt,pi=np.pi)
        exec(kernel,{"__builtins__":{}},env)
        return env["res"]
    def evaluate(p,x,y,z):
        env=dict(p=p,x=x,y=y,z=z,erf2=erf2,pixel_size=SimpleNamespace(xy=105,z=275))
        exec(val,{"__builtins__":{}},env)
        return env["F"]
    return evaluate

def reference(fn,stack,x,y,z):
    x0,y0,z0=x-4,y-4,max(0,z-3)
    crop=stack[z0:z+4,y0:y+5,x0:x+5].astype(float)
    nz,ny,nx=crop.shape
    zz,yy,xx=np.indices(crop.shape,dtype=float)
    coords=[(xx+nx)*105,(yy+ny)*105,(zz+nz)*275]
    center=np.array([np.average(a,weights=crop) for a in coords])
    low=max(1,crop.min())
    p0=[139,310,*center,crop.max()-low,low]
    inf=np.inf
    res=least_squares(lambda p:(fn(p,*coords)-crop).ravel(),p0,x_scale="jac",
        bounds=([55,90,-inf,-inf,-inf,0,0],[240,600,inf,inf,inf,inf,inf]),
        ftol=1e-13,xtol=1e-13,gtol=1e-13)
    assert res.success
    offset=np.array([(x0-nx)*105,(y0-ny)*105,(z0-nz)*275])
    return np.r_[res.x[2:5]+offset,res.x[:2],res.x[5:],2*res.cost,center+offset]

def compare(a,d):
    fn=model(a.source)
    coords=[(7,8,5),(19,8,6),(32,8,5),(7,22,1),(19,22,6),(32,22,7)]
    z,y,x=np.indices((13,31,41))
    stack=np.full(x.shape,38.0)
    for i,(cx,cy,cz) in enumerate(coords):
        sigma=[96,105,128,109,160,84][i]
        p=np.array([sigma,225+i*35,(cx+.24)*105,(cy-.36)*105,(cz+.18)*275,800+i*85,0])
        stack+=fn(p,x*105,y*105,z*275)
    rng=np.random.default_rng(42)
    stack=np.round(stack+rng.normal(0,1.5,stack.shape)).astype(np.uint16)
    stack[2,4,3]=0
    tifffile.imwrite(d/"stack.tif",stack,photometric="minisblack",metadata=None)
    with (d/"spots.tsv").open("w",newline="") as stream:
        w=csv.writer(stream,delimiter="\t")
        w.writerow(["id","x","y","z"])
        for i,(x,y,z) in enumerate(coords):
            w.writerow([str(i),x+1,y+1,z+1])
    def run(name,stackname,spotname,expected):
        cmd=[a.java,"-jar",a.jar,"fish-quant","fit","--stack",d/stackname,"--spots",d/spotname,
             "--xy-nm","105","--z-nm","275","--radius-xy","4","--radius-z","3",
             "--sigma-xy-nm","55,139,240","--sigma-z-nm","90,310,600",
             "--out",d/name,"--no-config","--no-log"]
        r=subprocess.run(cmd,cwd=d,capture_output=True,timeout=100)
        if r.returncode!=expected: raise AssertionError((name,r.returncode,r.stderr[-700:]))
        if expected:
            assert not (d/name/"fits.tsv").exists()
            assert ("SKIP3" if expected==3 else "FAIL2") in r.stderr.decode()
    run("fits","stack.tif","spots.tsv",0)
    with (d/"fits/fits.tsv").open() as stream:
        out=list(csv.DictReader(stream,delimiter="\t"))
    assert [r["id"] for r in out]==[str(i) for i in range(len(coords))]
    names=["x_nm","y_nm","z_nm","sigma_xy_nm","sigma_z_nm","amplitude","background",
           "rss","centroid_x_nm","centroid_y_nm","centroid_z_nm"]
    actual=np.array([[float(r[k]) for k in names] for r in out])
    target=np.vstack([reference(fn,stack,*point) for point in coords])
    assert np.isfinite(actual).all() and np.isfinite(target).all()
    np.testing.assert_allclose(actual,target,rtol=2e-7,atol=1e-5)
    assert sum(r["clipped"]=="true" for r in out)==1
    assert all(r["outside_crop"]=="false" for r in out)
    run("missing","absent.tif","spots.tsv",3)
    (d/"bad.tsv").write_text("id\tx\ty\tz\nbad\t42\t1\t7\n")
    run("invalid","stack.tif","bad.tsv",2)
    return dict(candidates=len(out),matched_fields=int(actual.size),clipped=1,
                maximum_absolute_error=float(np.max(abs(actual-target))),
                missing_input_exit=3,bad_coordinate_exit=2)

def main():
    if not __debug__: raise RuntimeError("Keep assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("source","out","jar","java"):
        parser.add_argument("--"+k,type=Path,required=True)
    a=parser.parse_args()
    a.java=a.java.resolve()
    a.jar=a.jar.resolve()
    with tempfile.TemporaryDirectory() as t:
        results=compare(a,Path(t))
    report=dict(jar_sha256=sha(a.jar),source_sha256=PINS,results=results,
                reference="Pinned MATLAB voxel equations evaluated with NumPy and bounded SciPy least squares. MATLAB was not executed.")
    with a.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")

if __name__=="__main__":
    main()
