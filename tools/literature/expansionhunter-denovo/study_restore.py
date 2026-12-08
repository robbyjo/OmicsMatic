"""Restore verified input slices from the preceding public P179 study archive, within authorized local custody."""
import argparse,hashlib,json,tarfile
from pathlib import Path
DEFAULT=Path.home()/'.local/share/omicsmatic/expansionhunter/study-v1'
SHA='9c98f0d9e2be6ac48978452e93663f9be25e8a5c50670f1cf28685be4f54b57c'
INV='f83af6853384ec095eafc2440ba16b9c3a78f7d14f4149860b2d57ad04152835'
def main(root,src):
    root=root.resolve();root.mkdir(parents=True,exist_ok=True);p=src/'p179-expansionhunter-study.tar.gz'
    assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==SHA
    records=(src/'inventory.json').read_bytes();assert hashlib.sha256(records).hexdigest()==INV
    inv=json.loads(records);count=0
    with tarfile.open(p,'r|gz') as t:
        for m in t:
            n=m.name;keep=n in ('refs/supplement.txt','refs/mmc1.pdf','refs/PMC10806739.1.xml','refs/P179-ZFHX3-hg19.json','panel/selection.json') or (n.startswith('panel/')and n.endswith(('/region.bam','/region.bam.bai','/region.json')))
            if not keep:continue
            dest=(root/n).resolve();assert dest.is_relative_to(root) and m.isfile()
            data=t.extractfile(m).read();assert len(data)==inv[n][0]and hashlib.sha256(data).hexdigest()==inv[n][1]
            dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():assert dest.read_bytes()==data
            else:dest.write_bytes(data)
            count+=1
    assert count==278
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--previous',type=Path,default=DEFAULT);a=p.parse_args();main(a.root,a.previous)
