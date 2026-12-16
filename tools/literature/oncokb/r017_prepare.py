"""Acquire the open study matrices and SelectSim helper code, leaving out annotation database objects."""
import argparse
import hashlib
import json
import re
import tarfile
import urllib.request
from pathlib import Path

PIN='2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca'
NOTEBOOK='168408533045a13ca96155f0a524bbccb1a06a63'
UP=f'https://raw.githubusercontent.com/CSOgroup/SelectSim/{PIN}/'
NB=f'https://raw.githubusercontent.com/CSOgroup/SelectSim_analysis/{NOTEBOOK}/data_processing/notebook/genie_data_processing.ipynb'
ZEN='https://zenodo.org/records/13752870/files/'
SOURCES={
 'gam_utils.r':(UP+'R/gam_utils.r','e0e70074091dbff00d04844e5a0a68a4cbf56e35e789dfe54d832fe8cd2ac3c2'),
 'SelectSim-DESCRIPTION':(UP+'DESCRIPTION','c38f4d9517d434b590c90cc8946b03573824032878714e2aa99c59177172b34a'),
 'selectsim-data-doc.R':(UP+'R/data.R','8ab587630896c536be10932fd80e82d6018b5d754acfbebedbfb6e10e5637dfb'),
 'genie-source.ipynb':(NB,'ed7ad8e4420f6c60a1002379b95f2b3abb5cc8a3c3b7fb10e9d1e6e673071e7b'),
 'published-genie-matrices.tar':(ZEN+'supplementary_data_1.tar?download=1','43d49f5958fa17c4fc590ca7437775196a4a075ad41979521e59ef9d631e32a6'),
 'published-selectsim-inputs.tar':(ZEN+'supplementary_data_2.tar?download=1','48e168f296a2b13e2d2b7b5dce6763a40e49cc9a2d8b02272cfa45d267cb199f')}
def prepare(stage):
    stage.mkdir(parents=True,exist_ok=True)
    source_manifest={}
    for name,(url,expected) in SOURCES.items():
        p=stage/name
        if not p.exists():
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'OmicsMatic-public-study'}),timeout=180) as f:
                data=f.read()
            assert hashlib.sha256(data).hexdigest()==expected,name
            p.write_bytes(data)
        with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected,name
        source_manifest[name]=dict(url=url,bytes=p.stat().st_size,sha256=expected)
    for source in ['published-genie-matrices.tar','published-selectsim-inputs.tar']:
        with tarfile.open(stage/source) as t:
            for m in t:
                f=Path(m.name)
                if not m.isfile() or not f.name.endswith('.rds') or f.name.startswith('.') or f.is_absolute() or '..' in f.parts:continue
                if source=='published-genie-matrices.tar':
                    if len(f.parts)!=3:continue
                    dest=stage/'released'/f.parent.name/f.name
                else:
                    if '/pan_cancer/' not in m.name or ('gene_panel' in m.name and 'gene_panel/msk_panel_p_468_' not in m.name):continue
                    dest=stage/'final-inputs'/f.name
                dest.parent.mkdir(exist_ok=True,parents=True)
                dest.write_bytes(t.extractfile(m).read())
    nb=json.loads((stage/'genie-source.ipynb').read_text())
    raw=''.join(l for output in nb['cells'][51]['outputs'] for l in output.get('text',[]))
    out=['panel\tsamples\tgenes\tmissense\ttruncating']
    for part in raw.strip().split('\n\n'):
        lines=part.splitlines()
        low=re.match(r'^(.+?)\[1\]\s+(\d+)\s+(\d+)\s*$',lines[0])
        if low:
            panel,n,g=low.groups()
            assert lines[1].split()==['[1]',n,g]
        else:
            assert lines[0].endswith('NULL') and lines[1]=='NULL'
            panel,n,g=lines[0][:-4],'NA','NA'
        out.append('\t'.join([panel,n,g,lines[2].split()[1],lines[3].split()[1]]))
    assert len(out)==114
    (stage/'notebook-aggregates.tsv').write_text('\n'.join(out)+'\n')
    (stage/'sources.json').write_text(json.dumps(source_manifest,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',type=Path);prepare(p.parse_args().stage)
