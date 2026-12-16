"""Check the unchanged Cellpose 2.0 implementation on the earlier UQ CODEX image."""
import argparse
import hashlib
import json
import os
from pathlib import Path


def run(image, output, diameter, model_dir):
    os.environ["CELLPOSE_LOCAL_MODELS_PATH"]=str(model_dir)
    import numpy as np
    import tifffile
    import torch
    from cellpose import models
    from importlib.metadata import version
    assert version("cellpose")=="2.0"
    torch.set_num_threads(1)
    output.mkdir()
    network=models.CellposeModel(gpu=False,model_type="nuclei",net_avg=True)
    mask,_,_=network.eval(tifffile.imread(image),channels=[0,0],diameter=diameter,net_avg=True,
                          flow_threshold=.4,cellprob_threshold=0,min_size=15)
    tifffile.imwrite(output/"masks.tif",mask,metadata=None)
    result=dict(version=version("cellpose"),model="nuclei",diameter=diameter,ensemble=True,
                nuclei=int(np.sum(np.unique(mask)!=0)),mask_pixels=int(np.count_nonzero(mask)),
                mask_pixel_sha256=hashlib.sha256(np.ascontiguousarray(mask).tobytes()).hexdigest())
    (output/"summary.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image",type=Path);parser.add_argument("output",type=Path)
    parser.add_argument("--diameter",type=float,required=True);parser.add_argument("--models",type=Path,required=True)
    a=parser.parse_args();run(a.image,a.output,a.diameter,a.models)
