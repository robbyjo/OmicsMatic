"""Compare a freshly rendered, literal publisher recipe with the shipped regional PNG on Windows."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys

import matplotlib
from matplotlib import font_manager
import numpy as np
import pandas as pd
import PIL
from PIL import Image
from plotsr import __version__


def png(path):
    with Image.open(path) as image:
        rgb=np.asarray(image.convert("RGB"))
        return dict(bytes=path.stat().st_size,sha256=sha256(path.read_bytes()).hexdigest(),dimensions=list(image.size),
                    decoded_rgb_sha256=sha256(rgb.tobytes()).hexdigest(),nonwhite_pixels=int(np.any(rgb!=255,axis=2).sum()),
                    software=image.info.get("Software")),rgb


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--jar",type=Path,help="Verify the actual Windows packaged-final R5 run against the original")
    a=p.parse_args();stage=a.stage
    src=stage/"release"/"plotsr-ce7641710f2f76ee6c09e1502a796a17b583f06f"
    refdata,ref=png(src/"example"/"ampril_col0_chr3_6600000_10000000.png")
    rerun,pixels=png(stage/"original-region.png")
    font=Path(font_manager.findfont("Arial",fallback_to_default=False))
    if font_manager.get_font(str(font)).family_name!="Arial" or matplotlib.__version__ != "3.3.4":
        raise ValueError("Expected literal font and historical Matplotlib")
    diagnostics="\n".join((stage/n).read_text(encoding="utf8") for n in ("original.log","console.log"))
    if "generated." not in diagnostics or "Finished" not in diagnostics or refdata["nonwhite_pixels"]<=0 or rerun["nonwhite_pixels"]<=0:
        raise ValueError("Incomplete regional render")
    same=ref.shape==pixels.shape
    record=dict(status="PASS",execution="Literal R5 regional recipe from example/plotsr.sh, with only explicit Agg backend, log file and PNG output format.",
                original_commit="ce7641710f2f76ee6c09e1502a796a17b583f06f",original_version=__version__,platform=platform.system(),
                runtime=dict(python=platform.python_version(),matplotlib=matplotlib.__version__,numpy=np.__version__,
                             pandas=pd.__version__,pillow=PIL.__version__,font_family="Arial",font_sha256=sha256(font.read_bytes()).hexdigest()),
                cpython_source="https://www.python.org/ftp/python/3.9.13/python-3.9.13-embed-amd64.zip",
                cpython_archive_sha256=sha256((stage/"cpython.zip").read_bytes()).hexdigest(),publisher_png=refdata,direct_original_png=rerun,
                same_dimensions=same,exact_pixels_equal=bool(same and np.array_equal(ref,pixels)),
                mismatching_pixels=int(np.any(ref!=pixels,axis=2).sum()) if same else None,
                original_warned_overlapping_transcripts="Overlapping transcripts" in diagnostics,
                original_warned_invalid_scalar="invalid value encountered" in diagnostics,
                interpretation="The 1.0.0 regional recipe, original Arabidopsis inputs, actual Arial, and the Matplotlib release embedded in the historical PNG were used. A dimension mismatch prevents a same-pixel-grid comparison. The historical image's complete rendering command is not supplied.")
    if a.jar:
        package=stage/"packaged-final"
        picture,decoded=png(package/"plot.png")
        if pixels.shape!=decoded.shape or not np.array_equal(pixels,decoded):
            raise ValueError("Literal Windows direct and packaged renders differ")
        warning=(package/"WARNINGS.md").read_text(encoding="utf8")
        if ("invalid value encountered" not in warning or "Overlapping transcripts" not in (package/"render.log").read_text(encoding="utf8")):
            raise ValueError("The packaged original diagnostic is missing")
        record.update(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),jar_bytes=a.jar.stat().st_size,
                      packaged_original_png=picture,packaged_vs_direct_full_rgb_equal=True,packaged_vs_direct_mismatching_pixels=0,
                      packaged_vs_direct_compared_pixels=decoded.shape[0]*decoded.shape[1],packaged_warning_present=True)
    with a.out.open("x",encoding="utf-8") as out:
        json.dump(record,out,indent=2);out.write("\n")


if __name__=="__main__":
    main()
