"""Compare native 2D intensities to unmodified CellProfiler on constructed fluorescence image controls."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

CASES={
    "uint8":("labels.tif","u8.tif",1,1,None,"auto"),
    "uint16":("labels.tif","u16.tif",1,1,None,"auto"),
    "int8":("labels.tif","s8.tif",1,1,None,"auto"),
    "int16":("labels.tif","s16.tif",1,1,None,"auto"),
    "uint32":("labels.tif","u32.tif",1,1,None,"auto"),
    "explicit_divisor":("labels.tif","u16.tif",1,1,None,"4095"),
    "roi":("labels.tif","u16.tif",1,1,"roi.tif","auto"),
    "zero_roi":("labels.tif","u16.tif",1,1,"empty.tif","auto"),
    "single_plane_float":("labels.tif","float.tif",1,1,None,"auto"),
    "float_nan_inf":("labels.tif","nonfinite.tif",1,1,None,"auto"),
    "nonfinite_clipped":("labels.tif","nonfinite.tif",1,1,"finite_roi.tif","auto"),
    "planes":("labels_stack.tif","signal_stack.tif",2,2,None,"auto"),
    "no_cells":("empty.tif","u8.tif",1,1,None,"auto"),
    "full_frame":("full.tif","u8.tif",1,1,None,"auto"),
}


def make_inputs(target):
    import numpy as np
    import tifffile as tf
    target.mkdir(parents=True,exist_ok=False)
    y,x=np.indices((12,13))
    labels=np.zeros((12,13),np.uint16)
    labels[0:5,0:4]=1                 # touches frame and label 3
    labels[1:6,4:8]=3;labels[3,6]=0  # hole, inner and label-to-label edges
    labels[9,12]=4                   # singleton on frame edge
    labels[6:9,2:5]=6                # all-zero signal; original displacement can be NaN
    labels[9:12,5:8]=8               # completely excluded by roi; label gaps 2,5,7
    labels[7:11,9:12]=9
    u8=((17*x+29*y+7*x*y+3)%251).astype(np.uint8)
    u8[labels==6]=0
    u16=(u8.astype(np.uint16)*191+12).astype(np.uint16);u16[labels==6]=0
    s8=(u8.astype(np.int16)-125).astype(np.int8)
    s16=(u8.astype(np.int32)*253-32_000).astype(np.int16)
    u32=(u8.astype(np.uint64)*16_666_667).astype(np.uint32)
    for array,levels in [(s8,[-128,-1,0,127]),(s16,[-32768,-1,0,32767]),(u32,[0,2_147_483_647,2_147_483_648,4_294_967_295])]:
        array[0,0:4]=levels
        array[labels==6]=np.iinfo(array.dtype).min
    raw=((x-5)*0.2 + (y-4)*0.05).astype(np.float32);raw[labels==6]=0
    nf=raw.copy();nf[2,2]=np.nan;nf[3,7]=np.inf;nf[7,10]=-np.inf;nf[11,12]=np.nan
    roi=np.ones_like(u8);roi[labels==8]=0;roi[2:4,3:6]=0
    finite_roi=np.isfinite(nf).astype(np.uint8)
    frames=dict(labels=labels,u8=u8,u16=u16,s8=s8,s16=s16,u32=u32,roi=roi,empty=np.zeros_like(u8),
                full=np.ones_like(u8),finite_roi=finite_roi,**{"float":raw,"nonfinite":nf})
    for name,data in frames.items():
        tf.imwrite(str(target/(name+".tif")),data,photometric="minisblack",metadata=None)
    for name,data in [("labels_stack",np.stack([np.flip(labels,axis=1),labels])),
                      ("signal_stack",np.stack([np.flip(u16,axis=0),u16]))]:
        tf.imwrite(str(target/(name+".tif")),data,photometric="minisblack",metadata=None)


def original(source,target):
    import numpy as np
    import tifffile as tf
    import cellprofiler
    import cellprofiler_core.image as cpi
    import cellprofiler_core.measurement as cpm
    import cellprofiler_core.object as cpo
    from cellprofiler_core.pipeline import Pipeline
    from cellprofiler_core.preferences import set_headless
    from cellprofiler_core.workspace import Workspace
    from cellprofiler.modules.measureobjectintensity import MeasureObjectIntensity

    set_headless()
    target.mkdir(parents=True,exist_ok=False)
    for name,(lab,signal,lp,sp,mask,div) in CASES.items():
        with tf.TiffFile(str(source/signal)) as h:raw=h.pages[sp-1].asarray()
        with tf.TiffFile(str(source/lab)) as h:labels=h.pages[lp-1].asarray()
        image=cpi.Image()
        if div=="auto":
            image.set_image(raw,convert=True)
        else:
            image.set_image(raw.astype(np.float32)/float(div),convert=False)
        if mask:image.mask=tf.imread(str(source/mask)).astype(bool)
        cells=cpo.Objects();cells.segmented=labels;cells.parent_image=image
        sets=cpi.ImageSetList();iset=sets.get_image_set(0);iset.add("Signal",image)
        osset=cpo.ObjectSet();osset.add_objects(cells,"Cells")
        module=MeasureObjectIntensity();module.images_list.value="Signal";module.objects_list.value="Cells"
        m=cpm.Measurements()
        try:
            ws=Workspace(Pipeline(),module,iset,osset,m,sets)
            with np.errstate(all="ignore"):module.run(ws)
            features=sorted(f for f in m.get_feature_names("Cells") if f.startswith("Intensity_"))
            assert len(features)==15
            vals=[m.get_current_measurement("Cells",f) for f in features]
            with (target/(name+".tsv")).open("x",newline="") as stream:
                out=csv.writer(stream,delimiter="\t",lineterminator="\n")
                out.writerow(["ObjectNumber",*features])
                for i,row in enumerate(zip(*vals),1):out.writerow([i,*map(float,row)])
        finally:
            m.close()
    (target/"VERSION").write_text(str(cellprofiler.__version__)+"\n")


def read_table(path):
    with path.open(newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        names=reader.fieldnames
        rows=[{key:float(s) for key,s in row.items()} for row in reader]
    return names,rows


def compare(source,originals,jar,target):
    target.mkdir(parents=True,exist_ok=False)
    measured={}
    for name,(lab,signal,lp,sp,mask,div) in CASES.items():
        out=target/name
        cmd=["java","-jar",str(jar),"cellprofiler","measure","--labels",str(source/lab),"--image",str(source/signal),
             "--image-name","Signal","--image-plane",str(sp),"--label-plane",str(lp),"--divisor",div,"--out",str(out)]
        if mask:cmd.extend(["--mask",str(source/mask)])
        with (target/(name+".log")).open("w") as f:
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        columns,actual=read_table(out/"results/objects.tsv")
        editions={}
        for reference in originals:
            edition=(reference/"VERSION").read_text().strip()
            fields,rows=read_table(reference/(name+".tsv"))
            assert set(columns)==set(fields)|{"Pixels_Signal","EdgePixels_Signal"} and len(rows)==len(actual),(name,edition,columns,fields,len(actual),len(rows))
            err=0.0;nonfinite=0
            for i,(observed,expected) in enumerate(zip(actual,rows),1):
                assert observed["ObjectNumber"]==expected["ObjectNumber"]==i
                for f in fields[1:]:
                    v=observed[f];e=expected[f]
                    if math.isfinite(e):
                        diff=abs(v-e)
                        assert math.isclose(v,e,rel_tol=2e-6,abs_tol=2e-7),(edition,name,i,f,v,e)
                        err=max(err,diff)
                    else:
                        assert (math.isnan(e) and math.isnan(v)) or v==e,(edition,name,i,f,v,e)
                        nonfinite+=1
            editions[edition]={"max_abs_error":err,"matching_nonfinite_values":nonfinite}
        measured[name]={"objects":len(actual),"intensity_features":len(fields)-1,"editions":editions}
    receipt={"operation":"MeasureObjectIntensity, 2D Intensity category","jar_sha256":sha(jar),"cases":measured,
             "absolute_tolerance":2e-7,"relative_tolerance":2e-6,"input_sha256":{p.name:sha(p) for p in sorted(source.iterdir())}}
    (target/"ORIGINAL-COMPARISON.json").write_text(json.dumps(receipt,indent=2)+"\n")


def sha(file):
    h=hashlib.sha256()
    with file.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["inputs","original","compare"])
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--out",type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--original",type=Path,action="append")
    a=p.parse_args()
    if a.action=="inputs":make_inputs(a.inputs)
    elif a.action=="original":original(a.inputs,a.out)
    else:compare(a.inputs,a.original,a.jar,a.out)
