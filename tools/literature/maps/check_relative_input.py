"""Run the packaged original formatter on a relative symlink and on its regular target."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def check(java, jar, rscript, peaks, size, root):
    root.mkdir(parents=True, exist_ok=False)
    directory=root/"workflow-inputs"
    directory.mkdir()
    path=directory/"linked.peaks"
    path.symlink_to(os.path.relpath(peaks.resolve(),directory.resolve()))
    expected=sha(peaks)
    def run(source, name):
        out=root/name
        cmd=[java,"-jar",jar,"maps","format-peaks-original","--peaks",source,"--bin-size",str(size),
             "--rscript",rscript,"--out",out]
        subprocess.run(list(map(str,cmd)),check=True,capture_output=True,text=True)
        status=json.loads((out/"analysis-status.json").read_bytes())
        assert status["exit_code"]==0
        return out/"sig3Dinteractions.bedpe"
    regular=run(peaks,"regular")
    linked=run(path,"linked")
    assert sha(regular)==sha(linked) and sha(peaks)==sha(path)==expected
    return dict(status="PASS",jar_sha256=sha(jar),original_peak_sha256=expected,
                format_output_sha256=sha(regular),same_bedpe_bytes=True,input_unchanged=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","rscript","peaks","out","report"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--bin-size",type=int,required=True);p.add_argument("--java",default="java")
    a=p.parse_args()
    result=check(a.java,a.jar.resolve(),a.rscript,a.peaks.resolve(),a.bin_size,a.out.resolve())
    with a.report.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
    print(json.dumps(result))
