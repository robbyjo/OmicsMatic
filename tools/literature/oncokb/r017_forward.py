"""Prepare the diagnostic study MAF with independently calibrated recurring missense sites.

Zehir et al. MSK-IMPACT 2017, cBioPortal DataHub (ODbL 1.0).
Do not interpret this open, case-derived site control as historical OncoKB annotation.
"""
import urllib.request,urllib.parse,json,re,hashlib
REF='582e2862e963f6f13840625dfbdaa09e7dcca560'
ROOT='https://raw.githubusercontent.com/cBioPortal/datahub/'+REF+'/'
def pointer(name):
 req=urllib.request.Request(ROOT+name,headers={'User-Agent':'OmicsMatic-public-research'})
 with urllib.request.urlopen(req,timeout=50) as response:s=response.read().decode()
 m=re.search(r'oid sha256:([a-f0-9]+)\s+size (\d+)',s);return m[1],int(m[2])
def href(path):
 oid,size=pointer(path)
 data=json.dumps(dict(operation='download',transfers=['basic'],objects=[dict(oid=oid,size=size)])).encode()
 req=urllib.request.Request('https://nsssw8k94d.execute-api.us-east-1.amazonaws.com/objects/batch',data=data,headers={'Content-Type':'application/vnd.git-lfs+json','Accept':'application/vnd.git-lfs+json','User-Agent':'OmicsMatic-public-study'})
 with urllib.request.urlopen(req,timeout=50) as response:j=json.load(response)
 return j['objects'][0]['actions']['download']['href'],oid,size

import argparse
import csv
from collections import Counter,defaultdict
from pathlib import Path

STUDY='public/msk_impact_2017/'
PANEL='reference_data/gene_panels/'
def prepare(stage):
    source=stage/'impact-source';source.mkdir(exist_ok=True)
    out=stage/'forward';out.mkdir(exist_ok=True)
    seen={}
    def retrieve(path):
        name=Path(path).name
        url,oid,size=href(path);f=source/name
        if not f.is_file():
            with urllib.request.urlopen(url,timeout=120) as r:data=r.read()
            assert len(data)==size and hashlib.sha256(data).hexdigest()==oid
            f.write_bytes(data)
        with f.open('rb') as s:assert hashlib.file_digest(s,'sha256').hexdigest()==oid
        seen[name]=dict(repository_path=path,sha256=oid,bytes=size)
        return f
    def lines(path):
        with path.open(encoding='utf-8-sig') as f:yield from csv.DictReader((s for s in f if not s.startswith('#')),delimiter='\t')
    def write(name,header,rows):
        with (out/(name+'.tsv')).open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
    clinical={r['SAMPLE_ID']:r['PATIENT_ID'] for r in lines(retrieve(STUDY+'data_clinical_sample.txt'))}
    assays={r['SAMPLE_ID']:r['mutations'] for r in lines(retrieve(STUDY+'data_gene_panel_matrix.txt'))}
    assert set(clinical)==set(assays)
    genes={}
    for assay in sorted(set(assays.values())):
        panel=retrieve(PANEL+'data_gene_panel_'+assay.lower()+'.txt').read_text()
        row=next(s for s in panel.splitlines() if s.startswith('gene_list:')).split(':',1)[1]
        genes[assay]=list(dict.fromkeys(row.split()))
    assert set(genes)=={'IMPACT341','IMPACT410'}
    roster=list(dict.fromkeys(g for a in genes.values() for g in a))
    # Split by patient before looking at any labels, so paired specimens stay together.
    train={patient:int(hashlib.sha256(('msk-impact-2017-r017-v1:'+patient).encode()).hexdigest(),16)%5==0 for patient in set(clinical.values())}
    test=[x for x in clinical if not train[clinical[x]]]
    testset=set(test)
    maf=retrieve(STUDY+'data_mutations.txt')
    counts=Counter();field=Counter();test_events=[];patients_by_key=defaultdict(set);alleles_by_key=defaultdict(set);test_ids=set();full_ids=set()
    columns=['Tumor_Sample_Barcode','Hugo_Symbol','Variant_Classification','HGVSp_Short']
    for r in lines(maf):
        sid,g,c,h=[r[k] for k in columns];full_ids.add(sid);counts['maf_all']+=1
        if sid not in clinical:counts['absent_metadata']+=1;continue
        flag=r['Hotspot'];field[flag]+=1
        k=(g,re.sub('[A-Z]*$','',h[2:1000]))
        if sid in testset:
            test_ids.add(sid);test_events.append([sid,g,c,h]);continue
        counts['calibration_rows']+=1
        if c=='Missense_Mutation' and k[1] and k[1]!='NA' and g in roster:
            patients_by_key[k].add(clinical[sid]);alleles_by_key[k].add(h)
    keys={k for k,patients in patients_by_key.items() if len(patients)>=5}
    assert field=={'0':78220} and keys
    training_alleles=sum(len(alleles_by_key[k]) for k in keys)
    write('maf',columns,test_events)
    write('samples',['SAMPLE_ID','CENTER','SEQ_ASSAY_ID'],((s,'MSK',assays[s]) for s in test))
    write('genes',['gene'],((g,) for g in roster))
    write('panels',['SEQ_ASSAY_ID','Hugo_Symbol'],((a,g) for a,gs in genes.items() for g in gs))
    write('catalogue',['gene','mut'],sorted(keys))
    result=dict(source='Zehir et al., Nat Med 2017, doi:10.1038/nm.4333; cBioPortal DataHub msk_impact_2017',
        data_license='Open Data Commons Open Database License 1.0; original authors and cBioPortal DataHub credited. Reference grouping by observed independent calibration recurrence; no OncoKB database.',
        revision=REF,source_files=seen,metadata_samples=len(clinical),source_patients=len(train),
        calibration_patients=sum(train.values()),heldout_patients=sum(not v for v in train.values()),heldout_metadata_samples=len(test),
        heldout_MAF_samples=len(test_ids),heldout_MAF_rows=len(test_events),source_MAF_samples=len(full_ids),raw_Hotspot_labels=dict(field),
        calibration_distinct_site_keys=len(keys),calibration_distinct_protein_alleles=training_alleles,rows=dict(counts),
        real_panel_gene_counts={k:len(v) for k,v in genes.items()},ordered_gene_union_size=len(roster),
        rule='Training fold 0 of SHA-256 patient partitions mod 5, case-sensitive literal protein substring and terminal-uppercase removal. Keys require a missense position observed in at least five distinct calibration patients in the two real gene panels; test patients are disjoint. The source Hotspot field is zero throughout and supplies no annotation.',
        heldout_sample_labels_private=True)
    (stage/'forward-source.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',type=Path);prepare(p.parse_args().stage.resolve())
