"""Identify genome-wide-significant platelet associations in PAGE and match their alleles to the PAGE diabetes release."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

PLT='WojcikG_PMID_platelets.gz'
T2D='WojcikG_PMID_T2D_bmi.gz'
def key(row):return (row['Chr'],row['Position_hg19'],*sorted((row['Effect-allele'],row['Other-allele'])))
def finite(value):
    try:x=float(value)
    except (ValueError,TypeError):return None
    return x if math.isfinite(x) else None

def valid_p(value):
    x=finite(value)
    return x if x is not None and 0<=x<=1 else None


def run(root,dest):
    evidence=json.loads((root/'PAGE-SOURCES.json').read_bytes())
    for name,a in [(PLT,'GCST008039'),(T2D,'GCST008048')]:
        with (root/name).open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=evidence[a]['sha256']:raise ValueError('Changed source file')
    h={};significant=Counter();sample={};rowcounts={};missing=Counter();duplicate=Counter();direction=Counter()
    selected=dest.parent/'page-selected';selected.mkdir()
    for idx,name in enumerate((PLT,T2D)):
        full=root/name;n=0;ns=Counter()
        member=selected/(('platelet-P-lt-5e-8' if idx==0 else 'matched-diabetes')+'.tsv.gz')
        with gzip.open(full,'rb') as f,member.open('xb') as z,gzip.GzipFile(filename='',fileobj=z,mode='wb',mtime=0) as keep:
            first=f.readline();keep.write(first)
            fields=first.decode().rstrip('\r\n').split('\t')
            for raw in f:
                row=dict(zip(fields,raw.decode().rstrip('\r\n').split('\t'),strict=True))
                n+=1;ns[row['Sample-size']]+=1
                if idx==0:
                    p=valid_p(row['P-val'])
                    if p is None:missing[name]+=1;continue
                    if p>=5e-8:continue
                    if finite(row['Beta']) is None or finite(row['SE']) is None or float(row['SE'])<=0:
                        missing[name]+=1;continue
                    keep.write(raw)
                    k=key(row);significant[k[0]]+=1
                    if k in h:duplicate[name]+=1;h[k]['ambiguous']=True;continue
                    h[k]={'chr':k[0],'position':k[1],'rsid':row['rsid'],'EA':row['Effect-allele'],'OA':row['Other-allele'],
                          'beta_x':row['Beta'],'se_x':row['SE'],'p_x':p,'ambiguous':False}
                else:
                    r=h.get(key(row))
                    if r is None:continue
                    keep.write(raw)
                    if 'beta_y' in r:duplicate[name]+=1;r['ambiguous']=True;continue
                    b=finite(row['Beta']);se=finite(row['SE']);p=valid_p(row['P-val'])
                    if b is None or se is None or se<=0 or p is None:missing[name]+=1;continue
                    orient=1 if row['Effect-allele']==r['EA'] else -1
                    r.update({'beta_y':orient*b,'se_y':se,'p_y':p,'flip':orient==-1})
                    direction['reversed' if orient==-1 else 'same']+=1
        rowcounts[name]=n;sample[name]=dict(ns)
    matched=[v for v in h.values() if 'beta_y' in v and not v['ambiguous']]
    # One descriptive lead per chromosome, preselected only by the exposure P value.
    exemplar=[]
    for c in sorted({r['chr'] for r in matched}, key=lambda x:(0,int(x)) if x.isdigit() else (1,x)):
        exemplar.append(min((r for r in matched if r['chr']==c),key=lambda r:(r['p_x'],int(r['position']),r['EA'],r['OA'])))
    result={'status':'PASS','application_pair':'platelet count / type 2 diabetes','P177_S9_final_IV_count':15,
        'scope':'Source verification on consortium-wide PAGE summary rows. The P177 per-SNP inputs and Hispanic-only summary files are unavailable.',
        'reference_sources':evidence,'selected_source_members_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(selected.iterdir())},'genome_build':'GRCh37','original_data_rows':rowcounts,'observed_sample_sizes':sample,
        'exposure_genome_wide_significant_rows_by_chr':dict(significant),'distinct_exposure_significant_variant_keys':len(h),
        'matched_unique_outcome_records':len(matched),'allele_orientation_on_matching_records':dict(direction),
        'ambiguous_keys':sum(r['ambiguous'] for r in h.values()),'duplicate_records':dict(duplicate),'missing_or_invalid':dict(missing),
        'descriptive_lowest_exposure_p_per_chromosome_among_matched':exemplar}
    with dest.open('x') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();run(a.source,a.output)
