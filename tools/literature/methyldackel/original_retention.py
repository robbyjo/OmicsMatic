"""Retain the scientifically measured methylation outputs and verify every archived member."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_setup import sha

root=Path(sys.argv[1]).resolve();destination=Path(sys.argv[2]).resolve()
os.umask(0o077);destination.mkdir(mode=0o700,parents=True,exist_ok=True)
result=json.loads((root/'ORIGINAL-COMPARISON.json').read_text());assert result['status']=='PASS'
jar=result['jar_sha256']
members=sorted((f'direct/{case}/{file}',info['sha256']) for case,files in result['profiles'].items() for file,info in files.items())
assert len(members)==37
inventory={key:dict(bytes=(root/key).stat().st_size,sha256=digest) for key,digest in members}
for key,digest in members:
    assert sha(root/key)==digest
    assert sha(root/('packaged-'+jar[:12])/key.removeprefix('direct/'))==digest
archive=destination/('gm12878-methylation-'+jar[:16]+'.tar.gz')
if not archive.exists():
    part=Path(str(archive)+'.part')
    with tarfile.open(part,'x:gz') as tar:
        for key,digest in members:tar.add(root/key,arcname=key,recursive=False)
    part.rename(archive)
with tarfile.open(archive) as tar:
    assert tar.getnames()==list(inventory)
    for member in tar:
        with tar.extractfile(member) as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==inventory[member.name]['sha256']
inv=Path(str(archive)+'.inventory.json');inv.write_text(json.dumps(inventory,indent=2)+'\n')
report=dict(status='PASS',jar_sha256=jar,private_archive='$HOME/'+str(archive.relative_to(Path.home())),bytes=archive.stat().st_size,
    sha256=sha(archive),members=len(members),member_bytes=sum(v['bytes'] for v in inventory.values()),inventory_sha256=sha(inv),
    every_member_fully_reread=True,complete_source_and_packaged_outputs_identical=True,
    input_custody='The two source BAMs are retained byte-identically in the BWA-meth GM12878 archive, verified by original_inputs.py. The public FASTA generations are in ORIGINAL-REFERENCES.json.')
(root/'ORIGINAL-RETENTION.json').write_text(json.dumps(report,indent=2)+'\n')
print(len(members),archive.stat().st_size)
