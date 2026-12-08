"""Restore the two exact public upstream distributions and the published colon WGBS input."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
import urllib.request

ORIGINAL="metilene_v02-8.tar.gz"
CONDA="metilene-0.2.8-h031d066_3.tar.bz2"
SHA_ORIGINAL_ELF="41d56a10b8c6330df1cf56ad19a9e8e70be98d5b70c7305a6a504fc21892c026"
BS_COMMIT="303d335ce00cc0662dbe4ccdea57840723123e48"
SOURCES={
    ORIGINAL:("https://depot.galaxyproject.org/software/metilene/metilene_0.2.8_src_all.tar.gz",
              "d0bef6ebae4905290fae4c0794c1bffe46acd3fb9f228cb5e9c1fae268baed91"),
    CONDA:("https://conda.anaconda.org/bioconda/linux-64/"+CONDA,
           "0ccc7831f6665347c47cccd320a4977b5f67e8a812dc4b9974ca78c52bfbfbf1"),
}
EXPERIMENT={
    "human/BS.cancer.ex.rda":("data/BS.cancer.ex.rda","d29cec5951c53c908ee3c3b96264fa509c22583b7e959091447fe37dd6634d4d"),
    "references/create_BS.cancer.R":("inst/scripts/create_BS.cancer.R","30fcc3ffb549ec157e39ca81d2660c8e910212ce1edc076e9f906dcec2176100")
}
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def obtain(dest,url,digest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if not dest.exists():
        with urllib.request.urlopen(url,timeout=60) as src, dest.open("xb") as out:shutil.copyfileobj(src,out)
    if sha(dest)!=digest:raise ValueError(f"Digest mismatch for {dest.name}; inspect the local cache before retrying")
def member(archive, basename, target):
    with tarfile.open(archive) as t:
        matches=[x for x in t.getmembers() if x.isfile() and Path(x.name).name==basename]
        if len(matches)!=1:raise ValueError(f"Missing or ambiguous archive member {basename}")
        raw=t.extractfile(matches[0]).read()
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.exists() and target.read_bytes()!=raw:raise ValueError(f"Existing installed file differs: {target.name}")
    if not target.exists():target.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument("scratch",type=Path)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/metilene/0.2-8")
    p.add_argument("--prepare-human",action="store_true");o=p.parse_args()
    root=o.scratch.resolve();os.umask(0o077);bins=o.prefix/"bin";downloads=root/"downloads"
    for name,(url,digest) in SOURCES.items():obtain(downloads/name,url,digest)
    exe=bins/"metilene";other=bins/"metilene-bioconda"
    assert member(downloads/ORIGINAL,"metilene_linux64",exe)==SHA_ORIGINAL_ELF
    member(downloads/CONDA,"metilene",other)
    for path in (exe,other):path.chmod(0o755)
    parts={name:member(downloads/ORIGINAL,name,o.prefix/"share/original"/name)
           for name in ["LICENSE","README","manual.pdf","metilene_input.pl","metilene_output.pl","metilene_output.R"]}
    for name in ("metilene_input.pl","metilene_output.pl","metilene_output.R"):
        (o.prefix/"share/original"/name).chmod(0o755)
    helptext=subprocess.run([exe,"--help"],capture_output=True)
    assert "0.2-8" in (helptext.stdout+helptext.stderr).decode()
    runtime={"status":"PASS","license":"GNU General Public License v2; see distribution LICENSE",
             "study_version":"P174 does not report a metilene version or executable digest",
             "qualified_release":"0.2-8","source_site":"https://legacy.bioinf.uni-leipzig.de/Software/metilene/Downloads/",
             "archives":{name:{"url":url,"sha256":digest,"bytes":(downloads/name).stat().st_size} for name,(url,digest) in SOURCES.items()},
             "host_architecture":platform.machine(),"original_linux64_sha256":sha(exe),"bioconda_linux64_sha256":sha(other),
             "installed":"$HOME/.local/opt/omicsmatic/metilene/0.2-8","original_helper_sha256":parts}
    root.mkdir(parents=True,exist_ok=True)
    (root/"ORIGINAL-RUNTIME.json").write_text(json.dumps(runtime,indent=2)+"\n")
    if o.prepare_human:
        for local,(rel,digest) in EXPERIMENT.items():
            obtain(root/local,"https://raw.githubusercontent.com/bioc/bsseqData/"+BS_COMMIT+"/"+rel,digest)
        script=Path(__file__).with_name("original_count_matrix.R")
        subprocess.run(["Rscript","--vanilla",str(script),str(root)],check=True)
    print("Verified both metilene 0.2-8 distributions and original helpers")
if __name__=="__main__":main()
