"""Extract the source-keyed, single-channel public GSM8874477 registered grayscale crop used in the original CPU control."""
import argparse
import gzip
from pathlib import Path
import shutil
import tempfile
from PIL import Image


def crop(image,out,sparse):
    with tempfile.TemporaryFile() as decoded, gzip.open(image,"rb") as source:
        shutil.copyfileobj(source,decoded,length=4<<20)
        decoded.seek(0)
        Image.MAX_IMAGE_PIXELS=None
        with Image.open(decoded) as full:
            if full.size!=(26459,26459) or full.mode!="L":
                raise ValueError("Different expected registered grayscale slide dimensions or image mode")
            y=9803 if sparse else 10827
            tile=full.crop((11978,y,13002,y+1024))
            with out.open("xb") as target:
                tile.save(target,format="TIFF",compression="tiff_deflate")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--image",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--sparse",action="store_true")
    crop(**vars(p.parse_args()))
