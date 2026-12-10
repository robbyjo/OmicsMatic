"""Check the study-defined ancestry labels against the original PAGE accessions and observed file records."""
import argparse
import concurrent.futures
import csv
import hashlib
import io
import json
from pathlib import Path
import time
import urllib.request
import zlib

PREFIX='https://www.ebi.ac.uk/gwas/rest/api/v2/studies/'
BASE='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/'
TRAITS={'GCST008036':'Hypertension','GCST008038':'Mean corpuscular hemoglobin concentration',
        'GCST008039':'Platelet count','GCST008048':'Type 2 diabetes'}
RAW={'GCST008039':'WojcikG_PMID_platelets.gz','GCST008048':'WojcikG_PMID_T2D_bmi.gz'}
S8_N={'GCST008036':21936,'GCST008038':15522,'GCST008039':18949,'GCST008048':20480}


def fetch(url,dest,byte_range=False):
    if dest.exists():return
    headers={'Range':'bytes=0-65535'} if byte_range else {}
    for n in range(8):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=25) as r:
                if byte_range and (r.status!=206 or not r.headers['Content-Range'].startswith('bytes 0-65535/')):
                    raise ValueError('Incomplete file-range verification')
                b=r.read()
            if byte_range and len(b)!=65536:raise ValueError('Incomplete prefix')
            dest.write_bytes(b);return
        except OSError:
            if n==7:raise
            time.sleep(2+n)


def run(source):
    source.mkdir(exist_ok=True)
    jobs=[]
    for a in TRAITS:
        jobs.extend([(PREFIX+a,source/(a+'-study.json'),False),(PREFIX+a+'/ancestries',source/(a+'-ancestries.json'),False)])
    for a,name in RAW.items():jobs.append((BASE+a+'/'+name,source/(a+'-prefix.bin'),True))
    with concurrent.futures.ThreadPoolExecutor(4) as ex:list(ex.map(lambda t:fetch(*t),jobs))
    report={}
    for a,trait in TRAITS.items():
        s=json.loads((source/(a+'-study.json')).read_bytes())
        ancestries=json.loads((source/(a+'-ancestries.json')).read_bytes())['_embedded']['ancestries']
        counts={r['ancestral_groups'][0]['ancestral_group']:r['number_of_individuals'] for r in ancestries if r['type']=='initial'}
        if S8_N[a]!=counts['Hispanic or Latin American']:raise ValueError('Changed ancestry evidence')
        out={'Table_S8_trait':trait,'Catalog_trait':s['disease_trait'],'Table_S8_Hispanic_N':S8_N[a],
             'Catalog_full_discovery_N':sum(counts.values()),'Catalog_ancestry_counts':counts,
             'Catalog_source':PREFIX+a,'Catalog_ancestry_source':PREFIX+a+'/ancestries'}
        if a in RAW:
            b=(source/(a+'-prefix.bin')).read_bytes()
            raw=zlib.decompressobj(31).decompress(b)
            complete=raw[:raw.rfind(b'\n')+1].decode()
            rr=list(csv.DictReader(io.StringIO(complete),delimiter='\t'))
            out.update({'original_summary_source':BASE+a+'/'+RAW[a],'checked_first_compressed_bytes':len(b),
                'prefix_sha256':hashlib.sha256(b).hexdigest(),'complete_prefix_data_rows':len(rr),
                'distinct_observed_sample_sizes':sorted({int(r['Sample-size']) for r in rr}),
                'sample_size_minimum':min(int(r['Sample-size']) for r in rr),
                'first_observed_variant':{k:rr[0][k] for k in ('Chr','Position_hg19','rsid','Effect-allele','Other-allele','Sample-size','Beta','SE','P-val')}})
        report[a]=out
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('sources',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    with a.output.open('x',encoding='utf-8') as out:json.dump(run(a.sources),out,indent=2);out.write('\n')
