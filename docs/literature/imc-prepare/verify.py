# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare synthetic IMC data to checked upstream TXT, hot-pixel, stack and crop routines."""
import argparse
import ast
import csv
from hashlib import md5, sha256
import json
from os import PathLike
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import List, Optional, Sequence, Union
from xml.etree import ElementTree as ET
import h5py
import numpy as np
import pandas as pd
import scipy
from scipy.ndimage import maximum_filter
import skimage
from skimage.transform import resize
import tifffile


PINS = {
    "P040.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/PMC13645638.1.xml",
        "f29d120a4bc0c64762105d79ec6f3f53f79659097901d194decd3aa2069ef61b"
    ],
    "P040.cpproj": [
        "https://raw.githubusercontent.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/CellProfiler/1_prepare_ilastik.cpproj",
        "7195177527d69d15dcf66ec1a38025bda5560ede6fe5664d2a6f8bd16350ec49"
    ],
    "readimc-0.9.2-py3-none-any.whl": [
        "https://files.pythonhosted.org/packages/70/d8/eb0dd2938163902e6a5313416eb5f5463c26ea08fca6850a812aaf1eca46/readimc-0.9.2-py3-none-any.whl",
        "89eddc43dc1ad3bc8b5189d17aff4209bd47d153d51a3ead2c64893db5d4fd17"
    ],
    "imc_preprocessing.py": [
        "https://raw.githubusercontent.com/BodenmillerGroup/ImcSegmentationPipeline/v3.6/scripts/imc_preprocessing.py",
        "dfe4d90b7956caf234ab42a356b4d2209724e2c855e468a8b52acf6049cb6443"
    ],
    "_imcsegpipe.py": [
        "https://raw.githubusercontent.com/BodenmillerGroup/ImcSegmentationPipeline/v3.6/src/imcsegpipe/_imcsegpipe.py",
        "857a0aa3dcc40ea4a423a3a6048c0e9648b5066bf333a30d16c440f75c0134b4"
    ],
    "utils.py": [
        "https://raw.githubusercontent.com/BodenmillerGroup/ImcSegmentationPipeline/v3.6/src/imcsegpipe/utils.py",
        "0b0398d9850f6c08048972461240cc79ffcd8349d1aaad82d92a71428abefdea"
    ],
    "cropimage.py": [
        "https://raw.githubusercontent.com/BodenmillerGroup/ImcPluginsCP/a53bb7e1dea60b859d57677ea9a15281fa84d493/plugins/cropimage.py",
        "dfee30363539e9ab55361c5a81d36a60d0a0e5cd36262ec2cc25e4b82912f1d0"
    ],
    "resize.py": [
        "https://raw.githubusercontent.com/CellProfiler/CellProfiler/v4.2.4/cellprofiler/modules/resize.py",
        "def9a607c996c6c1286a6a31545a00e61ec42050b83b065230b783810af50c2f"
    ]
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def upstream(source):
    for name,(url,expected) in PINS.items():
        file=source/name
        require(file.is_file() and sha256(file.read_bytes()).hexdigest()==expected,f"Restore {name} from {url}")
    wheel=next(name for name in PINS if name.endswith(".whl"))
    sys.path.insert(0,str(source/wheel))
    import readimc
    require(str(source/wheel) in readimc.__file__,"Unexpected readimc import")
    env=dict(globals())
    # Load only the named functions from the exact pinned releases. No GUI, instrument or MCD dependencies.
    for filename,names in [("utils.py",["filter_hot_pixels","sort_channels_by_mass"]),
                           ("_imcsegpipe.py",["create_analysis_stacks"]),("cropimage.py",["crop_slice"])]:
        tree=ast.parse((source/filename).read_text(encoding="utf8"))
        defs=[f for f in ast.walk(tree) if isinstance(f,ast.FunctionDef) and f.name in names]
        require(len(defs)==len(names),"Missing source definitions")
        for f in defs:
            f.decorator_list=[]
        exec(compile(ast.Module(body=defs,type_ignores=[]),filename,"exec"),env)
    with h5py.File(source/"P040.cpproj") as project:
        pipeline=project["Measurements/2023-07-17-09-07-11/Experiment/Pipeline_Pipeline/data"][0].decode()
    for item in ["np.mean(x, axis=axis)*100","X Resizing factor:2","Y Resizing factor:2",
                 "Interpolation method:Bilinear","W width:500","H height:500",r"Optional Random Seed:\g<filename>"]:
        require(item in pipeline,"P040 project setting "+item)
    require('mode="symmetric"' in (source/"resize.py").read_text(encoding="utf8"),"CellProfiler resize boundary")
    require("hpf=50.0" in (source/"imc_preprocessing.py").read_text(encoding="utf8"),"stack threshold")
    article=" ".join(ET.parse(source/"P040.xml").getroot().itertext())
    require("Hot pixels were filtered" in article,"P040 methods")
    return readimc,env


def fixture(root):
    height,width=263,277
    header=["Start_push","End_push","Pushes_duration","X","Y","Z",
            "DNA(Ir191Di)","CD20(Dy161Di)","CD3(Er170Di)","CD45(Sm152Di)","(Xe131Di)"]
    panel=pd.DataFrame({"Metal Tag":["Ir191","Sm152","Er170","Dy161","Xe131"],
                        "full":[1,1,1,1,0],"ilastik":[1,1,1,0,0]})
    panel.to_csv(root/"panel.csv",index=False)
    yy,xx=np.mgrid[:height,:width]
    planes=np.stack([((xx*(k+1)+3*yy)%27)+k+.25 for k in range(5)])
    planes[0,:6,:8]=3
    planes[0,0,0]=54
    planes[0,3,3]=53
    planes[1,200:204,105:109]=55000
    planes[2,20,40]=60000
    planes[3,45:74,21:29]=12000
    with (root/"roi.txt").open("w",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(header)
        for y in range(height):
            for x in reversed(range(width)):
                out.writerow([0,1,1,x,y,0,*planes[:,y,x]])
    return panel


def invoke(args,root,name,source,*flags,code=0):
    dest=root/name
    command=[args.java.resolve(),"-jar",args.jar.resolve(),"imc-prepare","convert","--input",source,
             "--panel","panel.csv","--out",name,*flags,"--no-log","--no-config"]
    result=subprocess.run(command,cwd=root,capture_output=True,text=True,errors="replace",timeout=120)
    require(result.returncode==code,f"{name} {result.returncode} {result.stdout} {result.stderr}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==code,"status")
    if code:
        marker={2:"FAIL2",3:"SKIP3"}[code]
        require(marker in result.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"),"warning")
        require(not list(dest.glob("*.tiff")) and not list(dest.glob("*.csv")),"partial products")
    return dest


def compare(path,expected):
    actual=tifffile.imread(path)
    require(actual.shape==expected.shape and actual.dtype==expected.dtype,
            f"{path.name} {actual.shape} {actual.dtype} versus {expected.shape} {expected.dtype}")
    different=int(np.count_nonzero(actual!=expected))
    require(different==0,f"{path.name} {different} mismatches, worst {np.max(abs(expected.astype(float)-actual))}")
    return {"shape_cyx":list(actual.shape),"samples":int(actual.size),"mismatches":different,
            "sample_sha256":sha256(actual.tobytes()).hexdigest()}


def verify(args,root):
    reader,env=upstream(args.source.resolve())
    panel=fixture(root)
    ref=root/"reference"
    ref.mkdir()
    with reader.TXTFile(root/"roi.txt") as txt:
        raw=txt.read_acquisition()
        tags=list(txt.channel_names)
        labels=list(txt.channel_labels)
    pd.DataFrame({"channel_name":tags,"channel_label":labels}).to_csv(ref/"roi.csv",index=False)
    tifffile.imwrite(ref/"roi.ome.tiff",raw,photometric="minisblack",metadata={"axes":"CYX"})
    out=invoke(args,root,"default","roi.txt","--pixel-um","1")
    tests={"raw":compare(out/"acquisition.ome.tiff",raw)}
    with tifffile.TiffFile(out/"acquisition.ome.tiff") as f:
        meta=ET.fromstring(f.ome_metadata)
        channels=meta.findall(".//{*}Channel")
        require([c.get("Fluor") for c in channels]==tags and
                [c.get("Name") for c in channels]==[l or t for l,t in zip(labels,tags)],"channel metadata")
    for key in ("full","ilastik"):
        selected=env["sort_channels_by_mass"](panel.loc[panel[key]==1,"Metal Tag"].tolist())
        env["create_analysis_stacks"](ref,ref,selected,suffix="_"+key,hpf=50.)
        require((out/f"acquisition_{key}.csv").read_text()==(ref/f"roi_{key}.csv").read_text(),"tag order")
        reference=tifffile.imread(ref/f"roi_{key}.tiff")
        tests[key]=compare(out/f"acquisition_{key}.tiff",reference)
    require(reference[-1,0,0]==3 and reference[-1,3,3]==53,"hot corner and exact cutoff")
    mean=np.minimum(reference.mean(axis=0)*100,65535).astype(np.float32)
    train=np.concatenate([mean[None],reference.astype(np.float32)])
    scaled=np.stack([resize(b,(2*b.shape[0],2*b.shape[1]),order=1,mode="symmetric") for b in train])
    scaled=np.rint(scaled).astype(np.uint16)
    tests["upscaled"]=compare(out/"acquisition_ilastik_s2.tiff",scaled)
    seed=int(md5(b"roi_ilastik.tiff").hexdigest(),16)%2**32
    slices=env["crop_slice"](scaled.shape[1:],w=500,h=500,flipped_axis=True,random_seed=seed)
    tests["project_crop"]=compare(out/"crop.tiff",scaled[(slice(None),*slices)])
    physical=invoke(args,root,"physical","roi.txt","--pixel-um","1","--crop-um","50","--crop-at","40,60")
    slices=env["crop_slice"](scaled.shape[1:],w=100,h=100,x=40,y=60,flipped_axis=True)
    tests["physical_crop"]=compare(physical/"crop.tiff",scaled[(slice(None),*slices)])
    require(pd.read_csv(physical/"crop.tsv",sep="\t").loc[0,"width_um"]==50,"physical extent")
    (root/"invalid.txt").write_text("invalid\n")
    invoke(args,root,"invalid","invalid.txt",code=2)
    invoke(args,root,"missing","absent.txt",code=3)
    return {"jar_sha256":sha256(args.jar.read_bytes()).hexdigest(),"references":PINS,"comparisons":tests,
            "inputs":{name:sha256((root/name).read_bytes()).hexdigest() for name in ("roi.txt","panel.csv")},
            "readimc":"0.9.2","numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,
            "skimage":skimage.__version__,"tifffile":tifffile.__version__,"h5py":h5py.__version__,
            "exit_codes":{"invalid_txt":2,"missing_txt":3}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","jar","java","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    with TemporaryDirectory(prefix="IMC controls ",dir=args.source.resolve()) as tmp:
        result=verify(args,Path(tmp))
    with args.out.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
