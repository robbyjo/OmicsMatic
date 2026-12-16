"""Run the project and check real MAFs against the genuine R filters and published matrices."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from itertools import zip_longest
from pathlib import Path


def rows(path):
    with path.open(newline='') as f:
        yield from csv.reader(f,delimiter='\t')


def compare(path, reference, binary):
    paired=zip_longest(rows(path),rows(reference))
    h1,h2=next(paired)
    assert h1==h2
    count=0; totals=[0]*(len(h1)-1) if not binary else [0]
    for actual,expected in paired:
        assert actual is not None and expected is not None
        assert actual==expected and len(actual)==len(h1), ('data row differs',count+1,path.name)
        count+=1
        if binary:
            assert set(actual[1:])<={'0','1'}
            totals[0]+=actual[1:].count('1')
        else:
            for j,x in enumerate(actual[1:]):totals[j]+=int(x)
    return dict(rows=count,fields=len(h1)-1,values=count*(len(h1)-1),totals=totals,
        different_rows=0,sample_order_matches=True,feature_order_matches=True)


def run(stage,jar,tag):
    destination=stage/(tag+"-replay")
    destination.mkdir()
    results={}
    for mode in ('control','forward-cup','forward','transport'):
        target=destination/('cli-'+mode);inputs=stage/mode
        cmd=['java','-Xmx1800m','-jar',str(jar),'oncokb','genie-matrix']
        for k in ('maf','genes','samples','panels','catalogue'):cmd+=['--'+k,str(inputs/(k+'.tsv'))]
        cmd+=['--out',str(target),'--no-config','--no-log']
        with (destination/('cli-'+mode+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
        if mode=='transport':
            subprocess.run(['/usr/bin/Rscript','--vanilla',str(Path(__file__).with_name('r017_matrix_transport.R').resolve()),str(stage),str(target)],cwd=stage,check=True)
            results[mode]=json.loads((stage/'transport-comparison.json').read_text())
            continue
        reference=stage/('oracle' if mode=='control' else 'oracle-'+mode)
        evidence={}
        for panel in sorted(target.glob('panel-*')):
            for k in ('missense','truncating'):
                evidence[panel.name+'-'+k]=compare(panel/(k+'.tsv'),reference/(panel.name+'-'+k+'.tsv'),True)
        evidence['tmb']=compare(target/'tmb.tsv',reference/'tmb.tsv',False)
        summary=list(csv.DictReader((target/'panels.tsv').open(),delimiter='\t'))
        for item in summary:
            for k in ('missense','truncating'):
                r=evidence[item['directory']+'-'+k]
                assert [int(item['samples']),int(item['genes']),int(item[k+'_positives'])]==[r['rows'],r['fields'],r['totals'][0]]
        evidence['panels']=[{k:(int(v) if k in ['samples','genes','missense_positives','truncating_positives'] else v) for k,v in r.items()} for r in summary]
        evidence['metadata_samples_without_a_maf_record']=sum(1 for _ in rows(target/'excluded-samples.tsv'))-1
        if tag=='qualified':
            manifest=(target/'manifest.yaml').read_text()
            for field,expected in [('maf_rows_without_metadata',2 if mode=='control' else 0),('maf_samples_without_metadata',1 if mode=='control' else 0)]:
                value=re.search(r'^'+field+r': (\d+)$',manifest,re.M)
                assert value and int(value[1])==expected
                evidence[field]=expected
        evidence['exit']=0;results[mode]=evidence
    missing=destination/'cli-missing'
    cmd=['java','-jar',str(jar),'oncokb','genie-matrix','--out',str(missing),'--no-config','--no-log']
    with (destination/'cli-missing.log').open('w') as f:ret=subprocess.run(cmd,stdout=f,stderr=f)
    assert ret.returncode==3
    with jar.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
    evidence=dict(operation='oncokb genie-matrix',package_sha256=digest,missing_input_exit=ret.returncode,
        original_source=json.loads((stage/'sources.json').read_text())['gam_utils.r'],
        measured_inputs=json.loads((stage/'forward-source.json').read_text()),
        published_CUP_lookup=json.loads((stage/'cup-source.json').read_text()),comparisons=results)
    (stage/('validation-'+tag+'.json')).write_text(json.dumps(evidence,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',type=Path);p.add_argument('--jar',type=Path,required=True)
    p.add_argument('--tag',choices=['candidate','qualified'],default='qualified')
    a=p.parse_args();run(a.stage.resolve(),a.jar.resolve(),a.tag)
