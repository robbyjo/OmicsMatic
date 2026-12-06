"""Restore six immutable public DeepRiPe score inputs and verify complete GCS generations."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

MONTI='https://raw.githubusercontent.com/HealthML/ukb-200k-wes-vep/a42fe7ee9cacce223003b8aac8b72f3006184fc7/deepripe/chr21/'
DEEP='https://raw.githubusercontent.com/PMBio/deeprvat/4dd101fa17ea147000ec8ac6d58c3bb5e4e30d0d/tests/annotations/test_data/merge_annotations/merge_annotations_small/input/'
FILES={'minus_scores.h5':'ca92ba0aa4e71fdaf0394e8d8ed45cfba7ac703cef1ab191096d8417dac81f24',
       'minus_vid.txt.gz':'5adb5b1b0f3b2b5e6eb129d4b37b3626210c56fe71ef54ed361257cdd17dbc44',
       'plus_scores.h5':'dfacca4095df93d3fd5ea1a11a2998380fddf12d02663be21781c2f6ededc114',
       'plus_vid.txt.gz':'555ec521064ada1a284527c55ad005fb6a4a8f0af5ca10259d27f58bbd1e6431',
       'test_hg2_deepripe.csv.gz':'07ce150b4a4d137731b712b199e13efdf03fa6156c42248f638601930030c953',
       'test_k5_deepripe.csv.gz':'48cd4302a1feeb3c5bebcb65644c00fada191fd1c337f7051d5cee0b36f80848'}
PREFIX='gs://fhs-data/joehanes/omicsmatic/references/deepripe/released-scores-v1/'


def digest(stream):
    h=hashlib.sha256(); size=0
    while data:=stream.read(1<<20):
        h.update(data);size+=len(data)
    return h.hexdigest(),size


def verify(directory):
    records=[]
    for name,expected in FILES.items():
        path=directory/name
        source=(DEEP if name.startswith('test_') else MONTI)+name
        if not path.exists():
            with urlopen(source) as f:path.write_bytes(f.read())
        with path.open('rb') as f:h,size=digest(f)
        if h!=expected:raise ValueError('Unexpected input '+name)
        uri=PREFIX+name
        cmd=['gcloud','storage','objects','describe',uri,'--format=json']
        metadata=subprocess.run(cmd,capture_output=True)
        if metadata.returncode:
            subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(path),uri],check=True)
            metadata=subprocess.run(cmd,capture_output=True,check=True)
        m=json.loads(metadata.stdout)
        gen=str(m['generation'])
        if int(m['size'])!=size:raise ValueError('Cloud size differs for '+name)
        with subprocess.Popen(['gcloud','storage','cat',uri+'#'+gen],stdout=subprocess.PIPE) as p:
            if digest(p.stdout)!=(expected,size) or p.wait():raise ValueError('Complete readback failed for '+name)
        records.append(dict(name=name,source=source,sha256=expected,bytes=size,uri=uri,generation=gen,
                            full_generation_readback_verified=True,restore=['gcloud','storage','cp',uri+'#'+gen,name]))
    return dict(status='PASS',objects=records,bytes=sum(r['bytes'] for r in records))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--references',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True)
    a=p.parse_args();a.references.mkdir(parents=True,exist_ok=True)
    a.receipt.write_text(json.dumps(verify(a.references),indent=2)+'\n')
