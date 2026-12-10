"""Record study-run metadata, strand/flag counts and source supplement checks for the public mouse capture study."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import urllib.request
from xml.etree import ElementTree as ET

def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def evidence(stage):
    from pypdf import PdfReader
    refs=json.loads((stage/'STUDY-REFERENCES.json').read_bytes())
    panel=json.loads((stage/'panel/panel.json').read_bytes())
    assert sha(stage/'window.bam') == sha(stage/'full-source-window.bam')
    header=subprocess.check_output(['samtools','view','-H','--no-PG',str(stage/'ERR3524874.cram')])
    pgs=[dict(v.split(':',1) for v in line.split('\t')[1:]) for line in header.decode().splitlines() if line.startswith('@PG')]
    selected=[]
    for line in pgs:
        program=line.get('PN')
        if program in ('bamadapterfind','bamadapterclip','bamsormadup','bamstreamingmarkduplicates','bam12auxmerge','bamreset'):
            selected.append(dict(program=program,release=line['VN'],id=line['ID'],parent=line.get('PP'),command=line['CL']))
    assert all(g['release']=='2.0.79' for g in selected)
    assert any(q['program']=='bam12auxmerge' and 'clipreinsert=1' in q['command'] for q in selected)
    run=refs['submitted_ena']; sample=ET.parse(stage/'SAMEA4689637.xml')
    attrs={a.findtext('TAG'):a.findtext('VALUE') for a in sample.findall('.//SAMPLE_ATTRIBUTE')}
    counts=json.loads((stage/'full-lane-original-flagstat.json').read_bytes())
    supp=[]
    for number,expected in [(1,'2c867701fc904682e168227cd2f721fe6ae4e345bda3deaf319862f9c34824f0'),(2,'d885578ef1985b469ae17adcc73fd08081d1aae62f0a240641eabc8860b59fe3')]:
        name=f'41586_2025_9762_MOESM{number}_ESM.pdf';source='https://pmc-oa-opendata.s3.amazonaws.com/PMC12804087.1/'+name;path=stage/name
        if not path.exists():urllib.request.urlretrieve(source,path)
        assert sha(path)==expected
        pages=[p.extract_text() or '' for p in PdfReader(path).pages]
        supp.append(dict(source=source,sha256=expected,bytes=path.stat().st_size,pages=len(pages),
                         biobambam_or_adapter_clip_pages=[p for p,s in enumerate(pages,1) if re.search(r'biobambam|adapter clipping|adaptor clipping',s,re.I)],
                         duplicate_pages=[p for p,s in enumerate(pages,1) if re.search('duplicat',s,re.I)]))
    return dict(status='PASS',study='P056',run=run['run_accession'],sample=run['sample_accession'],biological_source=dict(species=attrs['organism'],phenotype=attrs['PHENOTYPE'],sex=attrs['GENDER'],sample_title=sample.findtext('.//TITLE')),
                library=dict(layout=run['library_layout'],strategy=run['library_strategy'],selection=run['library_selection'],instrument=run['instrument_model']),
                software_header_sha256=hashlib.sha256(header).hexdigest(),source_programs=selected,
                original_whole_lane_flags={k:{t:v[t] for t in ['total','primary','duplicates','primary duplicates','secondary','supplementary']} for k,v in counts.items()},
                all_window_records=panel['window_alignment_records'],selected_complete_pairs=panel['intact_pairs'],
                indexed_window_bam_sha256=sha(stage/'full-source-window.bam'),range_window_bam_sha256=sha(stage/'window.bam'),
                chromosome18_reference=dict(length=90702639,md5='46fda2f7e6dbf91bff91d6703e004afb',bases_sha256='1ffc7c0f1533be0d7325fdd08cb178473901964e361e09ea89000d3621bfbefb',fasta_sha256=sha(stage/'reference.fa')),
                supplement_figures_and_tables=supp,manuscript_summary='The paper reports median target depth 308-fold across all tumour and normal samples after excluding PCR duplicates. This single-window experiment measures original flags and adapter operations; genotype and coverage-trait conclusions are outside its scope.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();s=a.stage.resolve()
    (s/'STUDY-INPUTS.json').write_text(json.dumps(evidence(s),indent=2)+'\n')
