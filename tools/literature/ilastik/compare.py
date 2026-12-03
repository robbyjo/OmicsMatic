"""Compare packaged ilastik results with direct upstream predictions and source TIFF probabilities."""
import argparse
import csv
import ctypes
import ctypes.util
import hashlib
import json
import os
from pathlib import Path
import subprocess
import h5py
import numpy as np
from PIL import Image

from prepare import MITO


def read_rgb16(path):
    with Image.open(path) as tiff:
        width,height=tiff.size
        assert tiff.tag_v2[258]==(16,16,16) and tiff.tag_v2[284]==1 and tiff.n_frames==1
    library=ctypes.CDLL(ctypes.util.find_library("tiff"))
    library.TIFFOpen.argtypes=[ctypes.c_char_p,ctypes.c_char_p];library.TIFFOpen.restype=ctypes.c_void_p
    library.TIFFReadScanline.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_uint32,ctypes.c_uint16]
    library.TIFFScanlineSize.argtypes=[ctypes.c_void_p];library.TIFFScanlineSize.restype=ctypes.c_ssize_t
    library.TIFFClose.argtypes=[ctypes.c_void_p]
    file=library.TIFFOpen(os.fsencode(path),b"r")
    if not file:raise ValueError("Cannot open source TIFF")
    try:
        data=np.empty((height,width,3),dtype=np.uint16)
        assert library.TIFFScanlineSize(file)==data[0].nbytes
        for y in range(height):
            assert library.TIFFReadScanline(file,data[y].ctypes.data,y,0)==1
        return data
    finally:
        library.TIFFClose(file)


def aligned(dataset,order):
    axes="".join(a["key"] for a in json.loads(dataset.attrs["axistags"])["axes"])
    values=dataset[()]
    for axis in list(axes):
        if axis not in order:
            index=axes.index(axis)
            assert values.shape[index]==1
            values=np.squeeze(values,axis=index);axes=axes.replace(axis,"")
    assert set(axes)==set(order)
    return values.transpose([axes.index(a) for a in order])


def stats(a,b):
    assert a.shape==b.shape
    d=np.abs(a.astype("float64")-b.astype("float64"))
    return dict(values=int(d.size),different=int(np.count_nonzero(d)),maximum=float(d.max()),mean=float(d.mean()))


def run(args,log):
    with log.open("w") as stream:
        result=subprocess.run([str(x) for x in args],stdout=stream,stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError("Failed command, see "+str(log))


def compare(jar,home,root,out):
    q=json.loads((root/"prepared.json").read_text())
    results={}
    def packaged(name,method,project,image,dataset,export):
        dest=out/name
        run(["java","-jar",jar,"ilastik","--method",method,"--home",home,"--project",project,"--image",image,
             "--dataset",dataset,"--export",export,"--out",dest],out/(name+".log"))
        return dest/"results"
    def direct(name,project,image,dataset,source,dtype,drange,output_range):
        dest=out/(name+".h5")
        run([home/"run_ilastik.sh","--headless","--project="+str(project),"--export_source="+source,
             "--output_format=hdf5","--output_filename_format="+str(dest),"--output_internal_path=direct",
             "--export_dtype="+dtype,"--pipeline_result_drange="+drange,"--export_drange="+output_range,
             str(image)+"/"+dataset],out/(name+".log"))
        return dest
    image=root/q["imc_input"];ds=q["imc_dataset"];imc=root/"IMCWorkflow.ilp"
    pred=packaged("imc","predict",imc,image,ds,"probabilities-u16")
    original=direct("imc-direct",imc,image,ds,"Probabilities","uint16","(0,1)","(0,65535)")
    with h5py.File(pred/"prediction.h5","r") as p,h5py.File(original,"r") as d:
        got=aligned(p["exported_data"],"yxc");actual=aligned(d["direct"],"yxc");expected=read_rgb16(root/q["imc_probabilities"])
        results["imc_direct"]=stats(got,actual)
        results["imc_deposited"]=stats(got,expected)
        results["imc_deposited"]["argmax_label_disagreements"]=int(np.count_nonzero(np.argmax(got,axis=-1)!=np.argmax(expected,axis=-1)))
        assert results["imc_direct"]["different"]==0
    movie=root/"mitocheck-two-frames.h5";model=root/"pixelClassification.ilp"
    # Original v1.4.0 rejects the example's v0.6 project while deserializing its saved ROI labels.
    fail=out/"legacy-project"
    def reject(command,log,code):
        with log.open("w") as stream:
            proc=subprocess.run([str(x) for x in command],stdout=stream,stderr=subprocess.STDOUT)
        assert proc.returncode==code
    reject(["java","-jar",jar,"ilastik","--method","predict","--home",home,"--project",model,"--image",movie,
            "--dataset","volume/data","--out",fail],out/"legacy.log",2)
    reject([home/"run_ilastik.sh","--headless","--project="+str(model),"--output_format=hdf5",
            "--output_filename_format="+str(out/"legacy-direct.h5"),str(movie)+"/volume/data"],out/"legacy-direct.log",1)
    assert "Rois do not intersect" in (out/"legacy-direct.log").read_text() and "Rois do not intersect" in (fail/"runtime.log").read_text()
    assert not (fail/"results").exists() and "0.6" in (fail/"WARNINGS.md").read_text()
    results["legacy_0_6_project"]=dict(original_failed=True,packaged_exit=2,reason="Stored label ROIs do not intersect in ilastik 1.4.0",successful_outputs=0)
    pred=packaged("imc-float","predict",imc,image,ds,"probabilities")
    original=direct("float-direct",imc,image,ds,"Probabilities","float32","(0,1)","(0,1)")
    with h5py.File(pred/"prediction.h5","r") as p,h5py.File(original,"r") as d:
        got=aligned(p["exported_data"],"yxc");actual=aligned(d["direct"],"yxc")
        results["imc_float_direct"]=stats(got,actual)
        assert results["imc_float_direct"]["maximum"]<=1e-6
    # Reopen the newly saved forest and apply it independently to the same image.
    fitted=packaged("imc-refit","retrain",imc,image,ds,"labels")
    fresh=direct("refit-direct",fitted/"trained.ilp",image,ds,"Simple Segmentation","uint16","(1,3)","(1,3)")
    with h5py.File(fitted/"prediction.h5","r") as p,h5py.File(fresh,"r") as d:
        results["retrained_labels"]=stats(aligned(p["exported_data"],"yxc"),aligned(d["direct"],"yxc"))
        assert results["retrained_labels"]["different"]==0
    result=json.loads((fitted/"prediction.json").read_text())
    assert len(result["training_image_sha256"])==14 and result["classes"]==["nucleus","cytoplasm","background"]
    results["training_lanes"]=len(result["training_image_sha256"])
    masks=out/"colocalization"
    run(["java","-jar",jar,"ilastik","--method","colocalization","--given-mask",root/"frame-0.tif","--target-mask",root/"frame-1.tif","--out",masks],out/"colocalization.log")
    with (masks/"colocalization.tsv").open() as stream:row=next(csv.DictReader(stream,delimiter="\t"))
    counts=q["reference_frame_counts"]
    assert all(int(row[k])==v for k,v in counts.items())
    assert float(row["p_target_given_condition"])==counts["dual_positive"]/counts["given_positive"]
    results["native_mask_counts"]=counts
    (out/"comparison.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for name in ("jar","home","root","out"):parser.add_argument(name,type=Path)
    a=parser.parse_args();a.out.mkdir()
    os.environ.update(LAZYFLOW_THREADS="2",LAZYFLOW_TOTAL_RAM_MB="2048")
    compare(a.jar.resolve(),a.home.resolve(),a.root.resolve(),a.out.resolve())
