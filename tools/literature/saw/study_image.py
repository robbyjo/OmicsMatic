"""Measure an original SAW ssDNA segmentation on a documented tile of a public, registered adrenal image."""
import argparse
import gzip
import json
from pathlib import Path
import sys

IMAGE_SOURCE="/opt/saw_v7.0.0_software/pipeline/register/"
MODEL=IMAGE_SOURCE+"register-v4.3.1/weights/cellseg_bcdu_SHDI_221008_tf.onnx"


def crop(args):
    import h5py
    import numpy as np
    import tifffile
    with h5py.File(args.h5ad) as f:
        xy=f["obsm/spatial"][:]
    centre=np.floor(np.median(xy,axis=0)).astype(int); x,y=map(int,centre-1024)
    with gzip.open(args.image,"rb") as stream:
        pixels=tifffile.imread(stream)
    assert pixels.ndim==2 and pixels.dtype==np.uint8 and x>=0 and y>=0
    tile=pixels[y:y+2048,x:x+2048];assert tile.shape==(2048,2048)
    tifffile.imwrite(args.out,tile)
    meta=dict(shape=list(pixels.shape),dtype=str(pixels.dtype),x_start=x,y_start=y,width=2048,height=2048,
              selection="The 2,048-square crop is centered on the floors of the median x and y of all 89,811 deposited historical cell centroids.",
              coordinate_convention="Published raw cell coordinate x as image column and y as image row; half-open crop.")
    args.meta.write_text(json.dumps(meta,indent=2)+"\n")


def segment(args):
    import tifffile
    sys.path.insert(0,IMAGE_SOURCE+"cellbin-cellbin_1.2.0.16")
    from cellbin.modules.cell_segmentation import CellSegmentation
    image=tifffile.imread(args.image)
    seg=CellSegmentation(model_path=MODEL,gpu=-1,num_threads=4)
    mask=seg.run(image)
    assert mask.shape==image.shape
    tifffile.imwrite(args.out,mask)


def census(args):
    import h5py
    import numpy as np
    from scipy import ndimage
    from scipy.spatial import cKDTree
    import tifffile
    meta=json.loads(args.meta.read_text());tile=tifffile.imread(args.image);raw=tifffile.imread(args.mask)
    assert raw.shape==tile.shape
    mask=raw>0;off=np.array([meta["x_start"],meta["y_start"]])
    with h5py.File(args.h5ad) as f: xy=f["obsm/spatial"][:]-off
    inside=(xy[:,0]>=0)&(xy[:,0]<tile.shape[1])&(xy[:,1]>=0)&(xy[:,1]<tile.shape[0])
    xy=xy[inside];inner=(xy[:,0]>=64)&(xy[:,0]<tile.shape[1]-64)&(xy[:,1]>=64)&(xy[:,1]<tile.shape[0]-64)
    interior=xy[inner]
    # A connected foreground object is only an image-mask component. Nearby biological
    # cells touching in this binary mask need not form separate components.
    labels,n=ndimage.label(mask,structure=np.ones((3,3),np.uint8))
    centres=np.array(ndimage.center_of_mass(mask,labels,np.arange(1,n+1)))[:,::-1]
    dist=cKDTree(centres).query(interior)[0]
    rounded=np.rint(interior).astype(int)
    info=dict(crop=meta,shape=list(mask.shape),mask_dtype=str(raw.dtype),mask_values=np.unique(raw).tolist(),
              foreground_pixels=int(mask.sum()),tested_pixels=int(mask.size),foreground_fraction=float(mask.mean()),
              eight_connected_components=int(n),all_published_centres_in_tile=len(xy),interior_published_centres=len(interior),
              centres_inside_foreground=int(mask[rounded[:,1],rounded[:,0]].sum()),
              median_centroid_to_nearest_component_centre_pixels=float(np.median(dist)),
              historical_centres_within_pixels={str(v):int((dist<=v).sum()) for v in (3,5,10,20)},
              historical_limit="The original cell boundaries and model settings were not deposited. Adjusted GEF cell centres and thresholded image components are different measurements.")
    if args.packaged_mask:
        other=tifffile.imread(args.packaged_mask);assert other.shape==raw.shape
        info["packaged_vs_original"]=dict(pixels=raw.size,different_pixels=int(np.count_nonzero(raw!=other)),
                                          equal_dtype=raw.dtype==other.dtype,exact=np.array_equal(raw,other))
    args.out.write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);sp=ap.add_subparsers(dest="mode",required=True)
    for cmd,opts in [("crop",["image","h5ad","out","meta"]),("segment",["image","out"]),
                     ("census",["image","mask","h5ad","meta","out"])]:
        parser=sp.add_parser(cmd)
        for opt in opts:parser.add_argument("--"+opt,type=Path,required=True)
        if cmd=="census":parser.add_argument("--packaged-mask",type=Path)
    a=ap.parse_args()
    {"crop":crop,"segment":segment,"census":census}[a.mode](a)
