"""Build or check the original Yak sources and installation used for each literature profile."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

LICENSE_REVISION="06342d9113675b7a2c84d911275ae5aa7b78bb6b"
LICENSE_ARCHIVE_SHA="6aa5f71ee8fceb4f42aab65c07aa8b2084eb2d22ce906f3d0137da24dfeb5027"

VERSIONS = {
    "r56": ("76db8e84c8435dd0aa18c93e06e85bcc0728ba72","0.1-r56",25488,"41547d502f9b944a85c88ad37efe10984ccd1422ba641a7e4478be7e666e1a58"),
    "r66": ("4bdd51dd6e5a765e8eb46721c3cef2a318c170bc","0.1-r66-dirty",27518,"8922fc101fd9ba64b7ca468664bc95fd85b9b10b97eff3fa5034927aeee6b3d8"),
}


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(2<<20),b""):h.update(b)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["install","verify"])
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--install-root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();rows={}
    for edition,(revision,version,size,sha) in VERSIONS.items():
        file=a.refs/("yak-"+revision+".tar.gz")
        if file.stat().st_size!=size or digest(file)!=sha:raise ValueError("Original archive changed: "+edition)
        exe=a.install_root/edition/"bin/yak"
        with tempfile.TemporaryDirectory() as tmp, tarfile.open(file) as tar:
            root=Path(tmp)
            src=root/("yak-"+revision)
            for member in tar.getmembers():
                dest=root/member.name
                if not dest.resolve().is_relative_to(src) or not (member.isdir() or member.isfile()):
                    raise ValueError("Unexpected source archive member")
                if member.isdir():dest.mkdir(parents=True,exist_ok=True)
                else:
                    dest.parent.mkdir(parents=True,exist_ok=True)
                    with tar.extractfile(member) as f,dest.open('wb') as out:shutil.copyfileobj(f,out)
            hdr=(src/"yak.h").read_text()
            if '#define YAKS_VERSION "'+version+'"' not in hdr:raise ValueError("Unexpected version macro")
            license_file=src/'LICENSE.txt'
            if edition=="r56":
                legacy=a.refs/("yak-license-"+LICENSE_REVISION+".tar.gz")
                if legacy.stat().st_size!=26219 or digest(legacy)!=LICENSE_ARCHIVE_SHA:
                    raise ValueError("License-only successor archive changed")
                with tarfile.open(legacy) as authority:
                    files={Path(m.name).relative_to("yak-"+LICENSE_REVISION):authority.extractfile(m).read()
                           for m in authority if m.isfile()}
                lic=files.pop(Path("LICENSE.txt"))
                old={f.relative_to(src):f.read_bytes() for f in src.rglob("*") if f.is_file()}
                if old!=files:raise ValueError("Official license-only successor differs in historical source files")
                license_file=root/'LICENSE-r56.txt'
                license_file.write_bytes(lic)
            license_text=license_file.read_text()
            if 'Permission is hereby granted, free of charge' not in license_text:raise ValueError("Unexpected license")
            if a.action=="install":
                if exe.exists():raise ValueError("Choose a new installation or verify the existing one")
                subprocess.run(["make","-j2"],cwd=src,check=True)
                exe.parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(src/"yak",exe);os.chmod(exe,0o755)
            reported=subprocess.check_output([str(exe),"version"],text=True).strip()
            if reported!=version:raise ValueError("Installed executable does not match source version")
            rows[edition]=dict(source_url="https://github.com/lh3/yak/tree/"+revision,version=reported,
                commit=revision,source_archive_bytes=size,source_archive_sha256=sha,license="MIT",
                license_source_revision=LICENSE_REVISION if edition=="r56" else revision,
                all_historical_source_files_identical_to_license_commit=True if edition=="r56" else None,
                license_sha256=digest(license_file),binary_bytes=exe.stat().st_size,binary_sha256=digest(exe),
                source_file_sha256={n:digest(src/n) for n in ["yak.h","count.c","htab.c","bbf.c","trioeval.c","Makefile"]})
    result=dict(status="PASS",profiles=rows,compiler=subprocess.check_output(["cc","--version"],text=True).splitlines()[0],
                notes=["Upstream r66 embeds the literal 0.1-r66-dirty in yak.h. The suffix alone does not establish a local source modification.",
                       "The released v0.1 tag is r56. P235 reports v0.1 for counting. P164 reports the exact r66 version text. Neither historical executable checksum is available.",
                       "Both versions use the upstream Makefile and its unmodified optimization, zlib, math and pthread flags. Build paths can change debug information and resulting binary checksums."])
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":main()
