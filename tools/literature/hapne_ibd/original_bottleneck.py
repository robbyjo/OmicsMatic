"""Recover the 39 true-IBD published BigBottleneck arms, preserving source headers and donor counts."""
import argparse,collections,gzip,hashlib,json,shutil,tarfile,urllib.request
from pathlib import Path
URL="https://zenodo.org/api/records/10024900/files/true_ibd.tar.gz/content"
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);r=a.parse_args().root.resolve();dest=r/"true-ibd-arms";dest.mkdir(exist_ok=True);manifest={};target="RESULTS/REPLICATE_2/BigBottleneck/"
    names={l.split("\t")[3]+".ibd.gz" for l in (r/"src/src/hapne/files/regions_grch37.txt").read_text().splitlines()[1:]}
    gen=set();digest=hashlib.sha256();total=0
    source=r/"refs/true_ibd.source.tar.gz"
    if not source.is_file():urllib.request.urlretrieve(URL,source)
    with source.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()=="a20fdd856bd3d09a13757c04d2fa56a0"
    truncated=[]
    with tarfile.open(source,mode="r|gz") as archive:
        for m in archive:
            if m.name.startswith("RESULTS/REPLICATE_1/BigBottleneck/") and m.name.endswith(".ibd.gz") and m.size==10:truncated.append(m.name.rsplit("/",1)[1])
            if not m.name.startswith(target):continue
            name=m.name[len(target):]
            if name not in names:continue
            if name in manifest:raise ValueError("Duplicate in source archive")
            p=dest/name
            with p.open("wb") as out:shutil.copyfileobj(archive.extractfile(m),out)
            with gzip.open(p,"rt") as f:
                count=0
                for row in f:
                    c=row.split("\t");assert len(c)==9
                    gen.update((int(c[0]),int(c[1])));assert float(c[6])>=0;count+=1
            with p.open("rb") as f:h=hashlib.file_digest(f,"sha256").hexdigest()
            manifest[name]=dict(bytes=p.stat().st_size,sha256=h,rows=count);total+=count
            if set(manifest)==names:break
    assert set(manifest)==names and len(truncated)==4
    census=dict(haplotype_identifiers=len(gen),minimum=min(gen),maximum=max(gen),full_contiguous=set(range(min(gen),max(gen)+1))==gen)
    (r/"bottleneck-source.json").write_text(json.dumps(dict(source=URL,source_md5="a20fdd856bd3d09a13757c04d2fa56a0",chosen_replicate=2,rejected_replicate_1_truncated_gzip_members=sorted(truncated),member_prefix=target,arm_members=manifest,records=total,census=census),indent=2)+"\n")
if __name__=="__main__":main()
