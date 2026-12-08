"""Archive official source, the release wheel, and the complete 39-arm reference subset with generation readback."""
import argparse,concurrent.futures,gzip,hashlib,json,subprocess,tarfile,urllib.request
from pathlib import Path
HASH="1c0d794ff6b733823a5cfce49ebdac039a0534a1"
WHEEL="hapne-1.20240807-py3-none-any.whl"
BASE="gs://fhs-data/joehanes/omicsmatic/references/hapne-ibd/original/"
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def put(row):
    p,url=row;h=sha(p);uri=BASE+p.name
    result=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],text=True,capture_output=True)
    if result.returncode and not any(x in result.stderr.lower() for x in ("precondition","412","conditionnotmet")):raise RuntimeError(result.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));g=str(meta["generation"]);assert int(meta["size"])==p.stat().st_size
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+g],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==h and proc.wait()==0
    return dict(name=p.name,source=url,uri=uri,generation=g,bytes=p.stat().st_size,sha256=h,crc32c=meta.get("crc32c_hash") or meta["crc32c"],full_readback=True,restore=["gcloud","storage","cp",uri+"#"+g,"refs/"+p.name])
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--include-bottleneck",action="store_true");o=a.parse_args();r=o.root.resolve();p=r/"refs";rows=[]
    urls={WHEEL:"https://files.pythonhosted.org/packages/75/29/f224af697188fd1f704b5a971490cfbbdb6b38c8cde176f90647cbda0606/"+WHEEL,
          "HapNe-"+HASH+".tar.gz":"https://codeload.github.com/PalamaraLab/HapNe/tar.gz/"+HASH,
          "demographies.tar.gz":"https://zenodo.org/api/records/10024900/files/demographies.tar.gz/content"}
    for name,url in urls.items():
        f=p/name
        if not f.exists():urllib.request.urlretrieve(url,f)
        rows.append((f,url))
    assert sha(p/WHEEL)=="4773fbf2c020e7f997449873ebba962f80f5b265594c1007d47ba43cc78221c4"
    if o.include_bottleneck:
        scientific=json.loads((r/"bottleneck-source.json").read_text());files={k:r/"true-ibd-arms"/k for k in scientific["arm_members"]}
        assert len(files)==39 and all(sha(f)==scientific["arm_members"][k]["sha256"] for k,f in files.items())
        files["bottleneck-source.json"]=r/"bottleneck-source.json";archive=p/"true-ibd-rep2-BigBottleneck-39arms.tar"
        with tarfile.open(archive,"w") as t:
            for name,f in sorted(files.items()):
                member=tarfile.TarInfo(name);member.size=f.stat().st_size;member.mode=0o644
                with f.open("rb") as inp:t.addfile(member,inp)
        rows.append((archive,dict(url=scientific["source"],selector=scientific["member_prefix"],member_hashes="bottleneck-source.json inside the archive")))
        full=p/"true_ibd.source.tar.gz"
        assert sha(full)=="c4348617fc9cb3dc9454f3bc3acfb4fde7e798297e7acf89a9d2856c2d3e4a68"
        rows.append((full,dict(url=scientific["source"],zenodo_md5=scientific["source_md5"],recoverable_simulated_scenarios=40)))
    with concurrent.futures.ThreadPoolExecutor(5) as e:refs=list(e.map(put,rows))
    (r/"ORIGINAL-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=refs,bytes=sum(x["bytes"] for x in refs)),indent=2)+"\n")
if __name__=="__main__":main()
