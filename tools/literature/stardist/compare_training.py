"""Fit the original API on disjoint public 3D patches and compare its held-out predictions."""
import json
from pathlib import Path
import sys
import numpy as np
import tensorflow as tf
import tifffile
from csbdeep.utils import normalize
from stardist import Rays_GoldenSpiral
from stardist.models import Config3D,StarDist3D

def main(root):
    r=Path(root).resolve()
    c=r/"controls"
    tf.keras.utils.set_random_seed(42)
    def pair(split):
        return ([normalize(tifffile.imread(c/(split+"-image.tif")),1,99.8)],
                [tifffile.imread(c/(split+"-labels.tif"))])
    train=pair("train")
    valid=pair("validation")
    cfg=Config3D(axes="ZYX",n_channel_in=1,rays=Rays_GoldenSpiral(24,anisotropy=(1,1,1)),
        anisotropy=(1,1,1),grid=(1,1,1),train_patch_size=(16,16,16),train_epochs=2,
        train_steps_per_epoch=2,train_batch_size=1,train_tensorboard=False,use_gpu=False,
        unet_n_depth=1,unet_n_filter_base=8,train_n_val_patches=1)
    model=StarDist3D(cfg,name="baseline",basedir=str(r/"direct-training"))
    model.train(*train,validation_data=valid,seed=42)
    direct=StarDist3D(None,name="baseline",basedir=str(r/"direct-training"))
    packaged=StarDist3D(None,name="model",basedir=str(r/"runs/train/results"))
    x=valid[0][0]
    fields={}
    for key,a,b in zip(["probability","distances"],direct.predict(x),packaged.predict(x),strict=True):
        np.testing.assert_allclose(a,b,rtol=1e-5,atol=1e-5)
        fields[key]=dict(compared=int(a.size),max_absolute_difference=float(np.max(np.abs(a-b))),range=[float(np.min(a)),float(np.max(a))])
        assert np.ptp(a)>0
    (r/"training-comparison.json").write_text(json.dumps(fields,indent=2)+"\n")

if __name__=="__main__":
    main(sys.argv[1])
