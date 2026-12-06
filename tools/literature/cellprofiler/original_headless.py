"""Build the original 2D SaveImages control and compare native adapter results with its headless export."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def pipeline(dest,output_dir):
    from cellprofiler_core.preferences import set_headless,ABSOLUTE_FOLDER_NAME
    set_headless()
    from cellprofiler_core.pipeline import Pipeline
    from cellprofiler_core.modules.images import Images
    from cellprofiler_core.modules.metadata import Metadata
    from cellprofiler_core.modules.namesandtypes import NamesAndTypes,ASSIGN_ALL,LOAD_AS_GRAYSCALE_IMAGE
    from cellprofiler_core.modules.groups import Groups
    from cellprofiler.modules.saveimages import SaveImages,FN_SINGLE_NAME,FF_TIFF,BIT_DEPTH_8
    from cellprofiler_core.setting.text import Directory
    p=Pipeline()
    nt=NamesAndTypes();nt.assignment_method.value=ASSIGN_ALL;nt.single_load_as_choice.value=LOAD_AS_GRAYSCALE_IMAGE
    nt.single_image_provider.value="Signal"
    save=SaveImages();save.image_name.value="Signal";save.file_name_method.value=FN_SINGLE_NAME
    save.single_file_name.value="measured-signal";save.file_format.value=FF_TIFF
    save.bit_depth.value=BIT_DEPTH_8;save.overwrite.value=False
    save.pathname.value=Directory.static_join_string(ABSOLUTE_FOLDER_NAME,str(output_dir.resolve()))
    for n,m in enumerate((Images(),Metadata(),nt,Groups(),save),1):
        m.module_num=n;p.add_module(m)
    with dest.open("x") as f:p.dump(f,save_image_plane_details=False)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(project,image_dir,exe,out):
    out.mkdir(parents=True,exist_ok=False)
    with (out/"log").open("w") as log:
        subprocess.run([str(exe),"-c","-r","-p",str(project),"-i",str(image_dir),"-o",str(out),
                        "-t",str(out),"-d",str(out/"done")],stdout=log,stderr=subprocess.STDOUT,check=True)
    if (out/"done").read_text().strip()!="Complete":raise RuntimeError("Original pipeline did not complete")


def check_image(path1,path2):
    import numpy as np
    from PIL import Image
    with Image.open(path1) as left,Image.open(path2) as right:
        a,b=np.asarray(left).copy(),np.asarray(right).copy()
    np.testing.assert_array_equal(a,b)
    return {"height":int(a.shape[0]),"width":int(a.shape[1]),"equal_pixels":int(a.size),
            "dtype":str(a.dtype),"pixel_sha256":hashlib.sha256(a.tobytes()).hexdigest()}


def packaged(project,images,reference,exe,jar,out,edition):
    from original_measurements import sha
    captured={p:(sha(p),p.stat().st_mtime_ns) for p in [project,reference,*images.iterdir()] if p.is_file()}
    print("Testing published SaveImages settings against a pre-existing external export",flush=True)
    cmd=["java","-jar",str(jar),"cellprofiler","run","--runtime",str(exe),"--version",edition,
         "--pipeline",str(project),"--image-dir",str(images),"--out",str(out),"--timeout-seconds","240"]
    subprocess.run(cmd,check=True)
    assert captured=={p:(sha(p),p.stat().st_mtime_ns) for p in captured}, "Original pipeline, export or input image changed"
    matches=list(out.rglob("measured-signal.tiff"))
    assert len(matches)==1,(len(matches),"expected one relocated SavedImage export")
    pixels=check_image(reference,matches[0])
    input_pixels=check_image(next(images.glob("*.tif")),reference)
    report={"edition":edition,"original_done":"Complete","authored_absolute_export_preserved":True,
            "input_pipeline_and_image_fingerprints_preserved":True,"input_image_sha256":sha(next(images.glob("*.tif"))),
            "absolute_pipeline_sha256":sha(project),"output_relative_path":str(matches[0].relative_to(out)),
            "exported_pixel_comparison":pixels,"source_to_original_pixels":input_pixels,"jar_sha256":sha(jar)}
    (out/"HEADLESS-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="action",required=True)
    mk=sub.add_parser("pipeline");mk.add_argument("--project",type=Path,required=True);mk.add_argument("--external-dir",type=Path,required=True)
    ref=sub.add_parser("original")
    for k in ["project","images","exe","out"]:ref.add_argument("--"+k,type=Path,required=True)
    image=sub.add_parser("images");image.add_argument("first",type=Path);image.add_argument("second",type=Path)
    adapter=sub.add_parser("packaged");adapter.add_argument("--edition",default="4.2.5",choices=["4.2.4","4.2.5","4.2.6"])
    for k in ["project","images","reference","exe","jar","out"]:adapter.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.action=="pipeline":pipeline(a.project,a.external_dir)
    elif a.action=="original":run(a.project,a.images,a.exe,a.out)
    elif a.action=="packaged":packaged(a.project,a.images,a.reference,a.exe,a.jar,a.out,a.edition)
    else:print(json.dumps(check_image(a.first,a.second),indent=2))
