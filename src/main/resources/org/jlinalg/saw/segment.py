"""Call the original SAW 7.0.1 CellBin registered ssDNA image example on CPU."""
import argparse
import json
import sys

import numpy as np
import tifffile

PIPELINE = "/opt/saw_v7.0.0_software/pipeline/register"
sys.path.insert(0, PIPELINE + "/cellbin-cellbin_1.2.0.16")
from cellbin.modules.cell_segmentation import CellSegmentation


def segment(image_path, destination, threads):
    image = tifffile.imread(image_path)
    if image.ndim != 2 or image.dtype not in (np.uint8, np.uint16):
        raise ValueError("Provide a single-channel registered uint8 or uint16 stain image TIFF")
    weight = PIPELINE + "/register-v4.3.1/weights/cellseg_bcdu_SHDI_221008_tf.onnx"
    model = CellSegmentation(model_path=weight, gpu="-1", num_threads=threads)
    mask = model.run(image)
    if mask.shape != image.shape or mask.dtype != np.uint8:
        raise ValueError("Unexpected CellBin segmentation dimensions or output dtype")
    tifffile.imwrite(destination, mask, compression="zlib")
    print(json.dumps({"shape": list(mask.shape), "foreground_pixels": int(np.count_nonzero(mask))}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image")
    parser.add_argument("destination")
    parser.add_argument("threads", type=int)
    args = parser.parse_args()
    segment(args.image, args.destination, args.threads)
