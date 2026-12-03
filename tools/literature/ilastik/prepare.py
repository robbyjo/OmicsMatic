"""Prepare original project inputs and reference images for ilastik qualification."""
import hashlib
import json
from pathlib import Path
import shutil
import zipfile
import h5py
import numpy as np
from PIL import Image

ROI = "Patient1_s0_a1_ac_ilastik_s2"
MITO = "mitocheck_94570_2D+t_01-53"


def extract(archive, member, out):
    path=Path(out)
    path.parent.mkdir(parents=True,exist_ok=True)
    def checksum(stream):
        h=hashlib.sha256()
        for block in iter(lambda:stream.read(1<<20),b""):h.update(block)
        return h.digest()
    if path.exists():
        with archive.open(member) as src,path.open("rb") as local:
            if checksum(src)!=checksum(local):
                raise ValueError("Existing file differs from the deposited member: "+str(path))
        return
    with archive.open(member) as src,path.open("xb") as dst:
        shutil.copyfileobj(src,dst)


def main():
    with zipfile.ZipFile("mitocheck.zip") as archive:
        for name in ("pixelClassification.ilp", MITO+".h5", MITO+"_export.h5"):
            extract(archive,"mitocheck_2d+t/"+name,name)
    two=Path("mitocheck-two-frames.h5")
    with h5py.File(MITO+".h5","r") as src:
        data=src["volume/data"]
        if two.exists():
            with h5py.File(str(two),"r") as dest:
                existing=dest["volume/data"]
                assert np.array_equal(existing[()],data[:2]) and existing.attrs["axistags"]==data.attrs["axistags"]
        else:
            with h5py.File(str(two),"x") as dest:
                obj=dest.create_dataset("volume/data",data=data[:2],compression="gzip")
                obj.attrs["axistags"]=data.attrs["axistags"]
    with h5py.File(MITO+"_export.h5","r") as f:
        data=f["volume/data"]
        assert "".join(a["key"] for a in json.loads(data.attrs["axistags"])["axes"])=="txyc"
        masks=[data[i,:,:,1].T>=0.5 for i in range(2)]
    for i,mask in enumerate(masks):
        path=Path("frame-"+str(i)+".tif")
        if path.exists():
            with Image.open(path) as current:assert np.array_equal(np.asarray(current),mask)
        else:
            Image.fromarray(mask.astype("uint8")).save(path)
    with h5py.File("IMCWorkflow.ilp","r") as model,zipfile.ZipFile("analysis.zip") as archive:
        lanes=model["Input Data/infos"]
        paths={}
        for lane in lanes:
            value=lanes[lane]["Raw Data/filePath"][()].decode()
            name,internal=value.split(".h5/")
            path=name+".h5"
            if not path.startswith("analysis/crops/") or ".." in Path(path).parts:
                raise ValueError("Unexpected crop path")
            extract(archive,path,path)
            paths[lane]=dict(file=path,dataset=internal)
        raw="analysis/ilastik/"+ROI+".h5"
        reference="analysis/ilastik/"+ROI+"_Probabilities.tiff"
        for name in (raw,reference):
            extract(archive,name,name)
    with h5py.File(raw,"r") as f:
        datasets=[]
        f.visititems(lambda k,v: datasets.append(k) if isinstance(v,h5py.Dataset) else None)
        assert len(datasets)==1
    q=dict(lanes=paths,imc_input=raw,imc_dataset=datasets[0],imc_probabilities=reference,
           reference_frame_counts=dict(pixels=int(masks[0].size),given_positive=int(masks[0].sum()),
           target_positive=int(masks[1].sum()),dual_positive=int((masks[0]&masks[1]).sum())))
    report=Path("prepared.json")
    if report.exists():assert json.loads(report.read_text())==q
    else:report.write_text(json.dumps(q,indent=2)+"\n")
    print(raw,datasets[0],len(paths),q["reference_frame_counts"])


if __name__=="__main__":
    main()
