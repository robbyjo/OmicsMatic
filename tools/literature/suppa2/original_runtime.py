"""Install two SUPPA2 source tags from verified archives, using an existing compatible interpreter."""
import argparse, hashlib, json, os, pathlib, shlex, subprocess, tarfile
from original_direct import SRC
from original_references import SHA, digest

MODULES=sorted(["eventClusterer.py","eventGenerator.py","fileMerger.py","psiCalculator.py","psiPerGene.py","significanceCalculator.py","suppa.py"]+
               ["lib/"+name+".py" for name in ("__init__","cluster_tools","diff_tools","event","gtf_store","optics","tools","var_event")])
def main():
    arg=argparse.ArgumentParser();arg.add_argument("root",type=pathlib.Path);arg.add_argument("--runtime",type=pathlib.Path,default=pathlib.Path.home()/".local/opt/omicsmatic/suppa2")
    arg.add_argument("--python",type=pathlib.Path,required=True,help="An existing Python 3 interpreter including the five source dependencies");a=arg.parse_args();runtime=a.runtime.resolve();python=a.python.absolute()
    dep="import json,sys,numpy,scipy,statsmodels,pandas,sklearn;print(json.dumps(dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__,statsmodels=statsmodels.__version__,pandas=pandas.__version__,sklearn=sklearn.__version__)))"
    packages=json.loads(subprocess.check_output([python,"-B","-c",dep]));result={}
    for v,commit in SRC.items():
        archive=a.root/"refs"/("SUPPA-v"+v+".tar.gz");assert digest(archive)==SHA[archive.name]
        loc=runtime/v;loc.mkdir(exist_ok=True,parents=True)
        with tarfile.open(archive) as src:
            for member in src:
                if not member.isfile():continue
                chunks=pathlib.PurePosixPath(member.name).parts
                if chunks[0]!="SUPPA-"+commit or any(x in ("..",".") for x in chunks):raise ValueError(member.name)
                if member.name.endswith(".pyc") or "__pycache__" in chunks:continue
                dest=loc.joinpath(*chunks[1:]);data=src.extractfile(member).read()
                if dest.exists():assert dest.read_bytes()==data,dest
                else:dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
        runner=loc/"bin/python";runner.parent.mkdir(exist_ok=True)
        if not runner.exists():
            runner.write_text("#!/bin/sh\nexec "+shlex.quote(str(python))+' "$@"\n');runner.chmod(0o755)
        assert json.loads(subprocess.check_output([runner,"-B","-c",dep]))==packages
        hashes={f:digest(loc/f) for f in MODULES};sig=hashlib.sha256("".join(f+" "+h+"\n" for f,h in hashes.items()).encode()).hexdigest()
        subprocess.run([runner,"-B",loc/"suppa.py","generateEvents","-h"],check=True,stdout=subprocess.DEVNULL)
        banner=subprocess.run([runner,"-B",loc/"suppa.py","--version"],capture_output=True,text=True)
        result[v]=dict(commit=commit,license="MIT",url="https://github.com/comprna/SUPPA/tree/"+commit,module_sha256=hashes,profile_sha256=sig,version_argument_status=banner.returncode,version_stdout=banner.stdout.strip(),runtime="$SUPPA_HOME/"+v,archive_sha256=digest(archive))
    (a.root/"ORIGINAL-RUNTIME.json").write_text(json.dumps(dict(status="PASS",python_dependencies=packages,releases=result),indent=2)+"\n")
if __name__=="__main__":main()
