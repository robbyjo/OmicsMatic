"""Verify a transferred public DEPICT software control, including two restored corruption tests."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile


def verify(java,jar,archive,expected_hash,mode,work):
    source_hash=hashlib.sha256(archive.read_bytes()).hexdigest()
    if source_hash!=expected_hash:
        raise ValueError('Transferred control differs from the producer.')
    work.mkdir(mode=0o700)
    folder='packaged-'+mode
    with tarfile.open(archive) as tar:
        members=tar.getmembers()
        if len(members)>525 or sum(m.size for m in members)>128<<20:
            raise ValueError('Unexpected control size')
        for m in members:
            if not (m.isdir() or m.isfile()) or Path(m.name).parts[:1]!=(folder,) or '..' in Path(m.name).parts or '\\' in m.name:
                raise ValueError('Unexpected control member')
        tar.extractall(work,filter='data')
    fit=work/folder
    args=[str(java),'-cp',str(jar),'org.jlinalg.cli.DepictToolsCli','--verify',str(fit)]
    checks=[]
    def check(name,expected):
        run=subprocess.run(args,capture_output=True,text=True)
        checks.append(dict(check=name,exit=run.returncode,expected=expected))
        if run.returncode!=expected:
            raise ValueError(name+' failed: '+run.stdout+run.stderr)
    check('complete saved fit',0)
    table=fit/('enrichment_tissueenrichment.txt' if mode=='tissues' else 'enrichment_genesetenrichment.txt')
    background=next((fit/'inputs').glob('*/permutation1.txt.gz'))
    for path,label in [(table,'removed final scientific term'),(background,'changed captured background')]:
        raw=path.read_bytes()
        try:
            path.write_bytes(b''.join(raw.splitlines(keepends=True)[:-1]) if path==table else raw+b'x')
            check(label,2)
        finally:
            path.write_bytes(raw)
    check('restored exact bytes',0)
    report=dict(mode=mode,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),transfer_sha256=source_hash,checks=checks)
    (work/'PORTABLE.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('java',type=Path)
    p.add_argument('jar',type=Path)
    p.add_argument('archive',type=Path)
    p.add_argument('sha256')
    p.add_argument('mode',choices=['tissues','gene-sets'])
    p.add_argument('new_directory',type=Path)
    a=p.parse_args()
    verify(a.java,a.jar,a.archive,a.sha256,a.mode,a.new_directory)
