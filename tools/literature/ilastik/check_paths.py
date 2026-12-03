"""Check moved training data and user-facing failures through the packaged CLI."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import h5py
from compare import aligned, stats


def main(jar,home,root,out):
    out.mkdir()
    q=json.loads((root/"prepared.json").read_text())
    rehomed=out/"moved.ilp"
    shutil.copyfile(root/"IMCWorkflow.ilp",rehomed)
    manifest=out/"lanes.tsv"
    rows=["lane\timage\tdataset"]
    for lane,v in q["lanes"].items():
        rows.append("\t".join((lane,str(root/v["file"]),v["dataset"])))
    manifest.write_text("\n".join(rows)+"\n")
    sample=q["lanes"]["lane0000"]
    image=root/sample["file"]
    def cli(name,method,model,runtime,opts,code):
        dest=out/name
        args=["java","-jar",str(jar),"ilastik","--method",method,"--home",str(runtime),"--project",str(model),
              "--image",str(image),"--dataset",sample["dataset"],"--export","labels","--out",str(dest),*opts]
        result=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True)
        assert result.returncode==code,(name,result.stdout)
        if code:
            assert not (dest/"results").exists() and (dest/"WARNINGS.md").is_file()
        return dest
    missing=cli("missing-lanes","retrain",rehomed,home,[],2)
    assert "--training-map" in (missing/"WARNINGS.md").read_text()
    unavailable=cli("missing-home","predict",rehomed,out/"no-such-home",[],3)
    assert "install.py" in (unavailable/"WARNINGS.md").read_text()
    mapped=cli("mapped","predict",rehomed,home,["--training-map",str(manifest)],0)
    reference=cli("original-lanes","predict",root/"IMCWorkflow.ilp",home,[],0)
    with h5py.File(str(mapped/"results/prediction.h5"),"r") as a,h5py.File(str(reference/"results/prediction.h5"),"r") as b:
        comp=stats(aligned(a["exported_data"],"yxc"),aligned(b["exported_data"],"yxc"))
    assert comp["different"]==0 and comp["values"]==250000
    state=dict(mapped_lanes=len(q["lanes"]),crop=comp,missing_training_images_exit=2,missing_runtime_exit=3)
    (out/"path-controls.json").write_text(json.dumps(state,indent=2)+"\n")
    print(json.dumps(state))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ("jar","home","root","out"):p.add_argument(key,type=Path)
    a=p.parse_args()
    main(a.jar.resolve(),a.home.resolve(),a.root.resolve(),a.out.resolve())
