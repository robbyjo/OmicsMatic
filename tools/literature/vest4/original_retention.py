"""Keep measured allele inputs and original scientific results on the authorized host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile

def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workspace',type=Path)
    parser.add_argument('destination',type=Path)
    args=parser.parse_args()
    root=args.workspace.resolve();dest=args.destination.resolve()
    os.umask(0o077)
    result=json.loads((root/'ORIGINAL-COMPARISON.json').read_text())
    assert result['status']=='PASS'
    dest.mkdir(parents=True,exist_ok=True,mode=0o700)
    members=['refs/P103-allele-scores.tsv','refs/P174.tsv','refs/panel.tsv','refs/source-panel.tsv.gz']
    for group in ('P103','P174','panel'):
        members.extend([f'direct-{group}/result.sqlite',f'packaged-{group}/original/result.sqlite',
                        f'packaged-{group}/annotations.tsv',f'packaged-{group}/transcripts.tsv'])
    target=dest/('measured-allele-scores-'+result['jar_sha256'][:16]+'.tar.gz')
    part=dest/(target.name+'.part')
    inventory={k:{'bytes':(root/k).stat().st_size,'sha256':sha(root/k)} for k in members}
    if not target.exists():
        with tarfile.open(part,'x:gz',compresslevel=6) as tar:
            for k in members:tar.add(root/k,arcname=k,recursive=False)
        part.rename(target)
    with tarfile.open(target,'r:gz') as tar:
        assert tar.getnames()==members
        for member in tar:
            with tar.extractfile(member) as stream:
                assert member.size==inventory[member.name]['bytes'] and hashlib.file_digest(stream,'sha256').hexdigest()==inventory[member.name]['sha256']
    inventory_file=dest/(target.name+'.inventory.json')
    inventory_file.write_text(json.dumps(inventory,indent=2)+'\n')
    report=dict(status='PASS',scope='Private measured allele data, original SQLite jobs, and packaged per-allele and per-transcript results. Reproducible software controls excluded.',
        private_archive='$HOME/'+str(target.relative_to(Path.home())),bytes=target.stat().st_size,sha256=sha(target),
        files=len(members),uncompressed_bytes=sum(v['bytes'] for v in inventory.values()),member_inventory_sha256=sha(inventory_file),
        every_member_fully_reread=True,jar_sha256=result['jar_sha256'])
    (root/'ORIGINAL-RETENTION.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['files'],report['bytes'],report['sha256'])

if __name__=='__main__':main()
