"""Compare P242's author-reported MAPIT column across its primary and supplemental tables."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import zipfile

import fitz
from study_prepare import ARCHIVE_SHA, PREFIX

PDF_SHA="f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"
XML_SHA="35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
TABLES={"MCH":"table_S4_MCH.csv","MCV":"table_S6_MCV.csv","Urate":"table_S10_URATE.csv","Height":"table_S8_HEIGHT.csv"}

def number(text):
    return Decimal(re.sub(r'\s+','',text).replace('−','-').replace('⇥10','e').replace('×10','e'))

def sigfig_agrees(precise,printed):
    unit=Decimal(1).scaleb(printed.as_tuple().exponent)
    return abs(precise-printed)<=unit/2

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def row(trait,snp,chrompos,sme,mapit,table):
    return dict(trait=trait,snp=snp,coordinates=chrompos.removeprefix('chr'),sme_reported=number(sme),
                mapit_reported=number(mapit),source_table=table)

def parse_pdf_page(doc,page,begin,fields):
    texts=doc[page-1].get_text().splitlines()
    lines=[s.strip() for s in texts[texts.index(begin)+1:] if s.strip()]
    if len(lines)%fields:
        raise ValueError("Unexpected layout of supplementary physical page "+str(page))
    return [lines[i:i+fields] for i in range(0,len(lines),fields)]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    archive=a.stage/'supplement-v0.0.2.zip'
    pdf=a.stage/'supplement.pdf'
    xmlpath=a.stage/'PMC12461027.xml.gz'
    raw=gzip.decompress(xmlpath.read_bytes())
    if (digest(archive),digest(pdf),hashlib.sha256(raw).hexdigest())!=(ARCHIVE_SHA,PDF_SHA,XML_SHA):
        raise ValueError('A source release changed')
    table=ET.fromstring(raw).find(".//table-wrap[@id='tbl2']")
    cells=[[''.join(el.itertext()) for el in tr] for tr in table.findall('.//tr')]
    if cells[0][6]!='p value (MAPIT)':
        raise ValueError('Primary MAPIT column moved')
    rows=[row(trait,snp,pos,sme,mapit,'Table 2') for trait,snp,pos,sme,_,__,mapit,*rest in cells[1:]]
    with fitz.open(pdf) as doc:
        if len(doc)!=28 or not all(doc[i].rotation==90 for i in (23,26)):
            raise ValueError('Supplement page layout changed')
        rows += [row(trait,snp,pos,sme,mapit,'Table S3') for trait,snp,pos,sme,_,__,mapit,*rest in parse_pdf_page(doc,24,'Ref.',9)]
        s12=parse_pdf_page(doc,27,'(MAPIT)',8)
    by_key={(r['trait'],r['snp']):r for r in rows}
    if len(rows)!=len(by_key) or len(rows)!=11 or len(s12)!=11:
        raise ValueError('Expected eleven unique published trait-locus comparisons')
    for trait,snp,sme,_,__,___,fame,mapit in s12:
        record=by_key[trait,snp]
        if number(mapit)!=record['mapit_reported'] or number(sme)!=record['sme_reported']:
            raise ValueError('Author-reported result differs in S12: '+snp)
        record['S12_MAPIT']=number(mapit)
        record['S12_FAME_missing']=fame=='NA'
    release={}
    with zipfile.ZipFile(archive) as z:
        names=[s for s in z.namelist() if s.endswith('.csv')]
        if len(names)!=8:
            raise ValueError('Unexpected number of reported summary-statistic files')
        for path in names:
            file=path.split('/')[-1]
            lookup={(t,s):r for (t,s),r in by_key.items() if TABLES[t]==file}
            by_id={s:r for (_,s),r in lookup.items()}
            count=0
            with z.open(path) as packed,io.TextIOWrapper(packed,encoding='utf8') as stream:
                data=csv.DictReader(stream)
                if data.fieldnames!=['id','chromosome','position','p','pve','trait','external_data']:
                    raise ValueError('Genome-wide SME summary schema changed')
                for x in data:
                    count+=1
                    if x['id'] not in by_id:
                        continue
                    r=by_id[x['id']]
                    if 'released_SME_p' in r or r['coordinates']!=x['chromosome']+':'+x['position']:
                        raise ValueError('Nonunique variant or changed coordinates')
                    r['released_SME_p']=number(x['p'])
                    r['published_SME_rounding_agrees']=sigfig_agrees(r['released_SME_p'],r['sme_reported'])
                    r['released_SME_table']=file
            release[file]=count
    if any('released_SME_p' not in r for r in rows) or not all(r['S12_MAPIT']==r['mapit_reported'] for r in rows):
        raise ValueError('Incomplete cross-table match')
    result=dict(status='PASS',pmcid='PMC12461027',genomewide_tests_are_SME=True,
                reported_MAPIT_subsample=10000,reported_discovery_samples=349411,reported_discovery_snps=543813,
                paper_rows=9,supplement_S3_rows=2,independently_repeated_S12_rows=11,
                MAPIT_below_0_05=sum(r['mapit_reported']<Decimal('.05') for r in rows),
                MAPIT_below_5e_8=sum(r['mapit_reported']<Decimal('5e-8') for r in rows),
                SME_rounding_matches=sum(r['published_SME_rounding_agrees'] for r in rows),
                release_csv_rows=release,all_sources_sha256=dict(xml=XML_SHA,supplement=PDF_SHA,release=ARCHIVE_SHA),
                rows=rows,scope='The MAPIT p-values are transcribed author results. The per-SNP full-precision deposited values and their cross-check are for SME. Controlled genotype and measured-trait inputs needed to recompute those historical MAPIT tests were unavailable.')
    with a.out.open('x',encoding='utf8') as f:
        json.dump(result,f,indent=2,default=str)
        f.write('\n')

if __name__=='__main__':
    main()
