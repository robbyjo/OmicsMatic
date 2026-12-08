"""Record or restore the original release assets, Perl modules and isolated Python libraries."""
import argparse,hashlib,json,os,shlex,subprocess,tarfile,urllib.request
from pathlib import Path
from original_references import digest,save
RELEASE="STAR-Fusion-v1.10.1"
SOURCE="https://github.com/STAR-Fusion/STAR-Fusion/releases/download/"+RELEASE+"/STAR-Fusion.v1.10.1.tar.gz"
STAR="https://codeload.github.com/alexdobin/STAR/tar.gz/refs/tags/2.7.8a"
PREFIX=Path.home()/".local/opt/omicsmatic/star-fusion/1.10.1"
def out(cmd):
    return subprocess.check_output(list(map(str,cmd)),text=True).strip()
def restore(d,r,receipt):
    r.mkdir(parents=True,exist_ok=False)
    def download(url,name,key):
        f=d/name
        if not f.is_file():urllib.request.urlretrieve(url,f)
        assert digest(f)==receipt[key];return f
    raw=download(SOURCE,"STAR-Fusion.v1.10.1.tar.gz","source_sha256")
    subprocess.run(["tar","xzf",raw,"--strip-components=1","-C",r],check=True)
    b=r/"bin";b.mkdir()
    with tarfile.open(download(STAR,"STAR-2.7.8a.tar.gz","star_source_sha256")) as source:
        member=next(x for x in source if x.name.endswith("/bin/Linux_x86_64_static/STAR"))
        (b/"STAR").write_bytes(source.extractfile(member).read());(b/"STAR").chmod(0o755)
    deb=d/"deb";deb.mkdir(exist_ok=True)
    for item in receipt["debian_modules"]:
        f=deb/item["file"]
        if not f.is_file():subprocess.run(["apt-get","download",item["package"]+"="+item["version"]],cwd=deb,check=True)
        assert digest(f)==item["sha256"]
        subprocess.run(["dpkg-deb","-x",f,r/"perllib"],check=True)
    env=r/"python"
    subprocess.run(["python3","-m","venv","--without-pip",env],check=True)
    subprocess.run(["python3","-m","pip","--python",env/"bin/python","install","--no-cache-dir",*receipt["python_libraries"]],check=True)
    paths=[r/"bin",r/"python/bin"]
    sources=[next((r/"perllib").glob("usr/lib/*/perl5/*/Set/IntervalTree.pm")).parents[1],r/"perllib/usr/share/perl5"]
    q=lambda v:shlex.quote(str(v))
    launcher=b/"star-fusion"
    launcher.write_text("#!/bin/sh\nexport PATH="+":".join(map(q,paths))+':"$PATH"\nexport PERL5LIB='+":".join(map(q,sources))+'${PERL5LIB:+:$PERL5LIB}\nexec '+q(r/"STAR-Fusion")+' "$@"\n')
    launcher.chmod(0o755)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path);p.add_argument("--prefix",type=Path,default=PREFIX)
    p.add_argument("--compare-restored",type=Path,help="independently restored ORIGINAL-RUNTIME.json to verify")
    p.add_argument("--restore",type=Path,help="original runtime receipt to restore in a new prefix");a=p.parse_args()
    d,r=a.stage.resolve(),a.prefix.resolve()
    if a.compare_restored:
        primary=d/"ORIGINAL-RUNTIME.json"
        assert json.loads(primary.read_text())==json.loads(a.compare_restored.read_text())
        save(d/"ORIGINAL-RESTORE.json",dict(status="PASS",runtime_receipt_sha256=digest(primary),
             restored_runtime_receipt_sha256=digest(a.compare_restored),identical_runtime_records=True,
             verification="Installed source and included FusionInspector, STAR executable, original tools' version checks, private Perl archives and Python package versions match following clean-prefix installation."))
        return
    if a.restore:restore(d,r,json.loads(a.restore.read_text()))
    release=out([r/"bin/star-fusion","--version"]);assert release=="STAR-Fusion version: 1.10.1"
    fi=subprocess.run([str(r/"FusionInspector/FusionInspector"),"--version"],capture_output=True,text=True)
    assert fi.returncode==0 and "FusionInspector version: 2.6.0" in fi.stderr+fi.stdout
    packages=json.loads(out(["python3","-m","pip","--python",r/"python/bin/python","list","--format=json"]))
    archive=d/"STAR-Fusion.v1.10.1.tar.gz"
    debs=[dict(file=f.name,package=out(["dpkg-deb","-f",f,"Package"]),version=out(["dpkg-deb","-f",f,"Version"]),sha256=digest(f)) for f in sorted((d/"deb").glob("*.deb"))]
    save(d/"ORIGINAL-RUNTIME.json",dict(status="PASS",release="1.10.1",commit="bd4da24434697199c980e5736665dbb1ae525f01",source=SOURCE,
        source_sha256=digest(archive),source_bytes=archive.stat().st_size,license="BSD-3-Clause",entry_point_sha256=digest(r/"STAR-Fusion"),
        fusioninspector_release="2.6.0",fusioninspector_gitlink="f8bb045adf188a0d9f800b5d6ee8df28e1027342",fusioninspector_sha256=digest(r/"FusionInspector/FusionInspector"),
        star=out([r/"bin/STAR","--version"]),star_sha256=digest(r/"bin/STAR"),star_source_sha256=digest(d/"STAR-2.7.8a.tar.gz"),
        perl=out(["perl","-e","print $^V"]),python=out([r/"python/bin/python","--version"]),samtools=out(["samtools","--version-only"]),
        python_libraries=sorted(x["name"]+"=="+x["version"] for x in packages),debian_modules=debs,launcher="$HOME/.local/opt/omicsmatic/star-fusion/1.10.1/bin/star-fusion"))
if __name__=="__main__":main()
