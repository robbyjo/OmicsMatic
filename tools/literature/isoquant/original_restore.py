"""Rebuild the original historical caller in a new user prefix from the verified source."""
import argparse,json,shlex,subprocess,sys,tarfile
from pathlib import Path
from original_runtime import sha

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--runtime-receipt",type=Path,required=True)
    p.add_argument("--minimap2",type=Path,required=True)
    a=p.parse_args()
    receipt=json.loads(a.runtime_receipt.read_text())
    assert sha(a.archive)==receipt["source_archive_sha256"] and sha(a.minimap2)==receipt["minimap2_sha256"]
    r=a.prefix.resolve()
    src,venv,binary=r/"source",r/"venv",r/"bin"
    src.mkdir(parents=True,exist_ok=False)
    with tarfile.open(a.archive) as archive:
        for member in archive.getmembers():
            parts=Path(member.name).parts
            if len(parts)>1:
                member.name=str(Path(*parts[1:]))
                archive.extract(member,src,filter="data")
    py=venv/"bin/python"
    subprocess.run([sys.executable,"-m","venv","--without-pip",str(venv)],check=True)
    subprocess.run([sys.executable,"-m","pip","--python",str(py),"install","--no-cache-dir",*receipt["python_distributions"]],check=True)
    binary.mkdir()
    for name in ("minimap2","k8","paftools.js"):
        tool=a.minimap2.resolve().parent/name
        if tool.is_file(): (binary/name).symlink_to(tool)
    launcher=binary/"isoquant"
    launcher.write_text("#!/bin/sh\nexport PATH="+shlex.quote(str(binary))+':"$PATH"\nexec '+shlex.quote(str(py))+" "+shlex.quote(str(src/"isoquant.py"))+' "$@"\n')
    launcher.chmod(0o755)
    assert subprocess.check_output([launcher,"--version"],text=True).strip()=="IsoQuant 3.5.0"

if __name__=="__main__":main()
