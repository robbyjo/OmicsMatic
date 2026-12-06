"""Recover exact TreeAnnotator code, licenses and primate posterior trees without extracting any sequence data."""
import argparse
import hashlib
import io
import json
import os
import tempfile
from pathlib import Path
from urllib.request import Request, urlopen
import zipfile

RELEASES = {"2.6.0": ("0c8adafd01daf237fd0320f643c6a04c08cfa78b", 8970323),
            "2.6.7": ("4da8b9baa95050aebc76e964bb30cf8247a6c32b", 9131961)}
TUTORIAL = "5bd82fa6a0dae938934a52b031922a640972b3b0"

class ZipRange(io.RawIOBase):
    def __init__(self,url,size):
        self.url,self.size,self.offset=url,size,0
    def seek(self,offset,whence=0):
        self.offset=offset if whence==0 else self.offset+offset if whence==1 else self.size+offset
        return self.offset
    def tell(self):
        return self.offset
    def read(self,size=-1):
        size=self.size-self.offset if size<0 else min(size,self.size-self.offset)
        if size<=0:
            return b""
        end=self.offset+size-1
        req=Request(self.url,headers={"Range":f"bytes={self.offset}-{end}"})
        with urlopen(req,timeout=90) as r:
            if r.status!=206 or r.headers.get("Content-Range")!=f"bytes {self.offset}-{end}/{self.size}":
                raise RuntimeError("The official software archive did not return the requested byte interval")
            data=r.read()
        if len(data)!=size:
            raise IOError("Short software archive read")
        self.offset+=size
        return data

def get(url):
    with urlopen(url,timeout=90) as f:
        return f.read()

def recover(path):
    path.mkdir(parents=True,exist_ok=True)
    objects={}
    pins=json.loads(Path(__file__).with_name("original_sources.json").read_text())
    def save(name,data,url,license):
        record={"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"source":url,"license":license}
        if name not in pins or record!=pins[name]:
            raise ValueError("Original release or tree source differs from qualification: "+name)
        dest=path/name
        dest.parent.mkdir(parents=True,exist_ok=True)
        if dest.exists() and dest.read_bytes()!=data:
            raise ValueError("Changed retained reference "+name)
        dest.write_bytes(data)
        objects[name]=record
    for version,(commit,size) in RELEASES.items():
        download=f"https://github.com/CompEvol/beast2/releases/download/v{version}/BEAST.v{version}.Windows.zip"
        source=f"https://raw.githubusercontent.com/CompEvol/beast2/{commit}/"
        with zipfile.ZipFile(ZipRange(download,size)) as archive:
            for wanted in ("beast.jar","launcher.jar"):
                members=[n for n in archive.namelist() if n.endswith("/lib/"+wanted) or n=="lib/"+wanted]
                if members:
                    name,=members
                    save(version+"/"+wanted,archive.read(name),download+"#"+name,"LGPL-2.1-or-later; third-party notices retained in JAR")
                elif wanted=="launcher.jar" and version=="2.6.0":
                    url=download.rsplit("/",1)[0]+"/launcher.jar"
                    save(version+"/"+wanted,get(url),url,"LGPL-2.1-or-later")
                else:
                    raise ValueError("Missing original runtime member "+wanted)
        for name in ("COPYING","src/beast/app/treeannotator/TreeAnnotator.java","release/Linux/bin/treeannotator"):
            save(version+"/"+name,get(source+name),source+name,"LGPL-2.1-or-later")
    prefix=f"https://raw.githubusercontent.com/Taming-the-BEAST/Introduction-to-BEAST2/{TUTORIAL}/"
    for name in ("LICENSE","precooked_runs/primate-mtDNA.trees","precooked_runs/primate-mtDNA_long.trees"):
        save("tutorial-LICENSE" if name=="LICENSE" else name.split("/")[-1],get(prefix+name),prefix+name,"CC BY 4.0, Taming the BEAST")
    return objects

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--record",type=Path,required=True)
    p.add_argument("--offline",action="store_true",help="verify already restored generation-specific source files")
    p.add_argument("--install-root",type=Path,help="install each checked original JAR plus COPYING under this directory")
    a=p.parse_args()
    pins=json.loads(Path(__file__).with_name("original_sources.json").read_text())
    rows=pins if a.offline else recover(a.refs)
    for key,pin in rows.items():
        source=a.refs/key
        if source.stat().st_size!=pin["bytes"] or hashlib.sha256(source.read_bytes()).hexdigest()!=pin["sha256"]:
            raise ValueError("Restored file does not match the release: "+key)
    if a.install_root is not None:
        for version in RELEASES:
            destination=a.install_root/version
            destination.mkdir(parents=True,exist_ok=True)
            for name in ("beast.jar","COPYING"):
                data=(a.refs/version/name).read_bytes()
                target=destination/name
                if target.exists():
                    if data!=target.read_bytes():
                        raise ValueError("Existing installation differs: "+str(target))
                    continue
                with tempfile.NamedTemporaryFile(dir=destination,delete=False) as tmp:
                    tmp.write(data)
                try:
                    os.link(tmp.name,target)
                except FileExistsError:
                    if target.read_bytes()!=data:
                        raise ValueError("Conflicting install for "+str(target))
                finally:
                    Path(tmp.name).unlink()
    a.record.write_text(json.dumps(rows,indent=2)+"\n")
