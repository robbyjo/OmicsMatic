"""Acquire the released P046 donor registry or inventory previously downloaded Pairix metadata."""
import argparse
import gzip
import hashlib
import json
import struct
import urllib.request
from pathlib import Path

SETS = {
    'IJ351':'4DNESJUEVTJO', 'IJ356':'4DNESHHY41CA', 'IJ361':'4DNESH3MRCN1',
    'IJ362':'4DNESMREHQ1N', 'IJ363':'4DNESN3EA3NH', 'IJ372':'4DNES5XZP2J1',
    'IJ373':'4DNES61KCOCN', 'IJ374':'4DNESJQD82N1', 'IJ375':'4DNESFKXFBFP',
    'IJ385':'4DNESQF8394E', 'IJ386':'4DNESC1MXOXI', 'IJ394':'4DNESR29PEGI'
}
BASE = 'https://data.4dnucleome.org'
ANCHORS = 'https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/Anchor.Merged.9.7.23.final.bb'
FEATURES = 'https://raw.githubusercontent.com/HuMingLab/MAPS/0dfac91b74f465f49b130ef3007de1857d62ba66/Arima_Genomics/genomic_features/hg38_F_GC_M_arima_5Kb_el.txt'

def public_metadata(folder):
    folder.mkdir(exist_ok=True, parents=True)
    def fetch_json(endpoint, name):
        with urllib.request.urlopen(BASE + endpoint + '/?format=json', timeout=90) as response:
            document = json.load(response)
        (folder / (name + '.json')).write_text(json.dumps(document, indent=2) + '\n')
        return document
    for sample, accession in SETS.items():
        meta = fetch_json('/experiment-set-replicates/' + accession, accession)
        if meta['status'] != 'released' or not any(':'+sample+'-' in label for label in meta['aliases']):
            raise ValueError('Unexpected sample or release status in ' + accession)
        pairs = [f for f in meta['processed_files'] if f.get('file_type_detailed') == 'contact list-combined (pairs)']
        if len(pairs) != 1 or pairs[0].get('status') != 'released':
            raise ValueError('Expected exactly one released donor contact list in ' + accession)
        item = fetch_json('/files-processed/' + pairs[0]['accession'], pairs[0]['accession'])
        if item.get('status') != 'released' or item.get('genome_assembly') != 'GRCh38':
            raise ValueError('Expected an explicitly released GRCh38 processed contact file')
    refs=folder/'reference-inputs';refs.mkdir(exist_ok=True)
    for url, name in [(ANCHORS,'P046-anchors.bb'), (FEATURES,FEATURES.rsplit('/',1)[1])]:
        with urllib.request.urlopen(url, timeout=120) as src, (refs/name).open('wb') as dst:
            while part:=src.read(4194304):dst.write(part)
        with (refs/name).open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
        if name=='P046-anchors.bb' and digest!='bf93901fa34a8936b476cfdc2edec335f7485362c3614851cf034cf0288f43af':
            raise ValueError('Published P046 universal anchor source changed')
        if name!='P046-anchors.bb':
            (refs/'features.json').write_text(json.dumps(dict(name=name,bytes=(refs/name).stat().st_size,sha256=digest,source_url=url),indent=2)+'\n')

def index_groups(folder):
    output={}
    autosomes={'chr'+str(n) for n in range(1,23)}
    for path in sorted((folder/'ranges').glob('*/*.px2')):
        selected={}
        with gzip.open(path,'rb') as source:
            if source.read(8)!=b'PX2.004\x01':raise ValueError('Expected 4DN Pairix 004')
            sequence_count,lines=struct.unpack('<IQ',source.read(12));source.read(40)
            names=source.read(struct.unpack('<I',source.read(4))[0]).rstrip(b'\0').decode().split('\0')
            if len(names)!=sequence_count:raise ValueError('Invalid Pairix sequence roster')
            for name in names:
                lo=hi=None
                a,b=name.split('|');keep=a==b and a in autosomes
                for _ in range(struct.unpack('<I',source.read(4))[0]):
                    tag,num_chunks=struct.unpack('<II',source.read(8));chunks=source.read(16*num_chunks)
                    if keep:
                        for first,last in struct.iter_unpack('<QQ',chunks):
                            lo=first if lo is None else min(lo,first);hi=last if hi is None else max(hi,last)
                source.read(8*struct.unpack('<I',source.read(4))[0])
                if keep:
                    if lo is None or lo>=hi:raise ValueError('Empty indexed chromosome group')
                    selected[a]=[lo,hi]
        if set(selected)!=autosomes:raise ValueError('Incomplete autosomal roster in '+path.name)
        output[path.stem]=selected
    if len(output)!=len(SETS):raise ValueError('Missing public index')
    (folder/'all-autosomal-index.json').write_text(json.dumps(output,indent=2)+'\n')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('operation',choices=['metadata','index'])
    cli.add_argument('--study',type=Path,required=True)
    args=cli.parse_args()
    if args.operation=='metadata':public_metadata(args.study)
    else:index_groups(args.study)
