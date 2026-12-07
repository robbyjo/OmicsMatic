"""Verify the publication source and upload reusable public references with complete generation readback."""
import argparse,concurrent.futures,gzip,hashlib,json,subprocess,tarfile,urllib.request,zipfile
from pathlib import Path
COMMIT="365deeff9149fc2b5a66da8fa3799637bcb30af3"
ARCHIVE="https://zenodo.org/api/records/20933696/files/SAIGE-main.zip/content"
BASE="gs://fhs-data/joehanes/omicsmatic/references/rareeffect/source/"
URLS={"plink.tgz":"https://codeload.github.com/chrchang/plink-ng/tar.gz/refs/tags/v2.0.0-a.6.16","savvy.tgz":"https://codeload.github.com/statgen/savvy/tar.gz/refs/tags/v2.1.0","shrinkwrap.tgz":"https://codeload.github.com/jonathonl/shrinkwrap/tar.gz/refs/tags/v1.2.0","superlu.tgz":"https://codeload.github.com/xiaoyeli/superlu/tar.gz/b814567e6cdeba61edffe45839a4043a46215c7a"}
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def bundle(out,files):
    with out.open("wb") as f,gzip.GzipFile(fileobj=f,mode="wb",filename="",mtime=0) as compressed,tarfile.open(fileobj=compressed,mode="w|") as t:
        for name,path in sorted(files.items()):
            info=tarfile.TarInfo(name);info.size=path.stat().st_size;info.mode=0o644
            with path.open("rb") as inp:t.addfile(info,inp)
def archive_tree(p):
    url="https://api.github.com/repos/saigegit/SAIGE/git/trees/"+COMMIT+"?recursive=1"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"OmicsMatic-research"}),timeout=90) as page:tree=json.load(page)
    assert not tree["truncated"]
    blobs={r["path"]:r["sha"] for r in tree["tree"] if r["type"]=="blob"}
    with zipfile.ZipFile(p) as z:
        assert z.comment.decode()==COMMIT
        files={member.split("/",1)[1]:member for member in z.namelist() if not member.endswith("/")}
        different=[]
        for name in sorted(blobs.keys() & files.keys()):
            data=z.read(files[name])
            if hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()!=blobs[name]:different.append(name)
    return dict(commit=COMMIT,github_tree=url,archive_files=len(files),tree_files=len(blobs),identical_git_blobs=len(blobs.keys() & files.keys())-len(different),different=different,only_in_git=sorted(blobs.keys()-files.keys()),only_in_archive=sorted(files.keys()-blobs.keys()),unprefixed_tag="5cf8fe849c58ea6b3965949ee0399ad983f91644",tag_distinction="v1.5.2 is the paper archive; 1.5.2 has different model and PRS code.")
def upload(data):
    p,sources=data;sha=digest(p);uri=BASE+p.name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
    if cp.returncode and not any(w in cp.stderr.lower() for w in ("precondition","conditionnotmet","412")):raise RuntimeError(cp.stderr)
    info=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    gen=str(info["generation"]);assert int(info["size"])==p.stat().st_size
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as readback:
        assert hashlib.file_digest(readback.stdout,"sha256").hexdigest()==sha and readback.wait()==0
    return dict(name=p.name,sources=sources,bytes=p.stat().st_size,sha256=sha,generation=gen,crc32c=info.get("crc32c_hash") or info["crc32c"],uri=uri,full_readback=True,restore=["gcloud","storage","cp",uri+"#"+gen,"refs/"+p.name])
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);args=a.parse_args();r=args.root.resolve();p=r/"refs";src=p/"SAIGE-main.zip"
    assert digest(src)=="5760e6503bad965539a2469722b6be9a38b13ffd969cbfcefbddd52101b7b86e"
    (r/"ORIGINAL-SOURCE.json").write_text(json.dumps(archive_tree(src),indent=2)+"\n")
    files={n:r/"deps"/n for n in URLS}
    files.update({f.name:f for f in (r/"r-downloads").glob("*.tar.gz")});assert len(files)==11
    build=p/"public-build-sources.tar.gz";bundle(build,files)
    origins=[dict(name=n,sha256=digest(f),url=URLS.get(n) or "https://cran.r-project.org/src/contrib/Archive/"+n.split("_")[0]+"/"+n) for n,f in sorted(files.items())]
    g=r/"fixtures/grm";panel=p/"1000g-phase3-grm-window-panel.tar.gz"
    bundle(panel,{n:g/n for n in ("common.vcf.gz","sources.json")})
    tasks=[(src,[ARCHIVE]),(build,origins),(panel,json.loads((g/"sources.json").read_text()))]
    with concurrent.futures.ThreadPoolExecutor(3) as ex:rows=list(ex.map(upload,tasks))
    (r/"ORIGINAL-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=rows,bytes=sum(t["bytes"] for t in rows)),indent=2)+"\n")
if __name__=="__main__":main()
