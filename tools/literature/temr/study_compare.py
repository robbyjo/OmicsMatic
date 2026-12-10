"""Audit the original P177 workbook, published figures and reported odds ratios using standard Python."""
import argparse
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

WORKBOOK_SHA='917a89ef62319481de2c9f5c149555deb2a5fb84cebd48ae5fc9c5d917fd4e69'
M='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
POPS=['East Asian','African','Hispanic/Latino']
# Reported odds ratios in the P177 Results/Application prose, independently exponentiated below.
PAPER_OR=[
(0,'Basophil count','Hypertension',.26),(2,'Glucose','Hypertension',2.16),
(0,'Diastolic blood pressure','Ischemic stroke',2.06),(2,'Diastolic blood pressure','Ischemic stroke',1.06),
(0,'Height','Ischemic stroke',.91),(0,'Mean corpuscular hemoglobin','Ischemic stroke',.92),
(1,'Triglyceride','Ischemic stroke',2.19),(0,'Diastolic blood pressure','MDD',.56),
(1,'Diastolic blood pressure','MDD',.57),(1,'Total cholesterol','MDD',1.25),(0,'Glucose','MDD',1.35),
(2,'Neutrophil count','Schizophrenia',1.91),(0,'Platelet count','Type 2 diabetes',.68),
(2,'Platelet count','Type 2 diabetes',.98),(2,'Lymphocyte count','Type 2 diabetes',.47),
(1,'Mean corpuscular hemoglobin concentration','Type 2 diabetes',2.35),(0,'Body mass index','Type 2 diabetes',2.16)]


def workbook(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=WORKBOOK_SHA:raise ValueError('Unrecognized published workbook')
    with ZipFile(path) as z:
        names=[s.get('name') for s in ET.fromstring(z.read('xl/workbook.xml')).iter(M+'sheet')]
        strings=[''.join(t.text or '' for t in si.iter(M+'t')) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        all_rows=[]
        for i in range(1,len(names)+1):
            out={}
            for r in ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).iter(M+'row'):
                cells={}
                for c in r.iter(M+'c'):
                    v=c.findtext(M+'v')
                    if v is not None:cells[re.sub(r'\d','',c.get('r'))]=strings[int(v)] if c.get('t')=='s' else v
                if cells:out[int(r.get('r'))]=cells
            all_rows.append(out)
    return names,all_rows


def data(rows):
    header=rows[2]; return [(n,{h:r.get(c) for c,h in header.items()}) for n,r in rows.items() if n>2 and r.get('A') and r.get('B')]


def finite(s):
    try:x=float(s)
    except (TypeError,ValueError):return None
    return x if math.isfinite(x) else None


def counts(records,threshold,exposures,positive=False):
    data=[r for r in records if r['exposure'] in exposures and (not positive or r['p']>0)]
    sig=[r for r in data if r['p']<threshold]
    return {'eligible':len(data),'significant':len(sig),
        'all_seven_other_p_available_and_none_significant':sum(len(r['other_p'])==7 and all(x>=threshold for x in r['other_p']) for r in sig),
        'no_available_other_p_below_threshold':sum(all(x>=threshold for x in r['other_p']) for r in sig),
        'no_other_p_available':sum(not r['other_p'] for r in sig)}


def main(path):
    names,sheets=workbook(path)
    corr={}; vnames=list(sheets[8][2].values())[3:9];corr_keys=[]
    for ln,r in data(sheets[8]):
        pair=(r['Exposure'],r['Outcome']);rho=[float(r[n]) for n in vnames]
        if pair in corr:raise ValueError('Duplicate S9 pair')
        corr[pair]={'n_instruments':int(r['n(SNP)']),'rho':rho,'source_row':ln}
        corr_keys.append(pair)
    exps={e for e,_ in corr};outcomes={o for _,o in corr};rep={'workbook_sha256':WORKBOOK_SHA,'sheet_names':names,
        'S9':{'distinct_pairs':len(corr),'distinct_exposures':len(exps),'distinct_outcomes':len(outcomes),
              'missing_from_16_by_5':sorted(set(itertools.product(exps,outcomes))-set(corr)),
              'any_absolute_rho_above_0.6':sum(max(map(abs,r['rho']))>.6 for r in corr.values()),
              'rho_column_order':vnames,'n_instruments_range':[min(r['n_instruments'] for r in corr.values()),max(r['n_instruments'] for r in corr.values())]},
        'applications':{},'reported_OR_checks':[]}
    indexed=[]
    for pi,pop in enumerate(POPS):
        rows=[];by={}
        for ln,r in data(sheets[10+pi]):
            pair=(r['Exposure'],r['Outcome']);p=finite(r['TEMR_pval1']);beta=finite(r['TEMR_beta1'])
            if pair in by or p is None or beta is None or not 0<=p<=1:raise ValueError(str((pop,ln,pair)))
            other={k:finite(v) for k,v in r.items() if 'pval' in k and not k.startswith('TEMR')}
            if len(other)!=7:raise ValueError('Expected seven other method columns')
            row={'exposure':pair[0],'outcome':pair[1],'beta':beta,'p':p,
                'other_p':[v for v in other.values() if v is not None],'source_row':ln}
            by[pair]=row;rows.append(row)
        indexed.append(by)
        a={'sheet':names[10+pi],'distinct_pairs':len(rows),'exposures':sorted({r['exposure'] for r in rows}),
           'overlap_with_S9_pairs':len(set(by)&set(corr)),'absent_from_S9':sorted(set(by)-set(corr)),
           'comparator_Ps_available_per_row':dict(sorted(Counter(len(r['other_p']) for r in rows).items())),
           'zero_temr_P':[{k:x[k] for k in ('exposure','outcome','beta','source_row')} for x in rows if x['p']==0],
           'bonferroni_rows':[{k:x[k] for k in ('exposure','outcome','beta','p','source_row')}|{'finite_comparator_p':len(x['other_p'])} for x in rows if x['p']<.05/80],
           'thresholds':{}}
        for t in (.05,.05/80):
            ii=sheets[9][5 if t==.05 else 15];col='BCD'[pi]
            a['thresholds'][str(t)]={'S10_reported_TEMR':int(ii[col]),'all_deposited_rows':counts(rows,t,{r['exposure'] for r in rows}),
                'S9_exposure_names':counts(rows,t,exps),'S9_exposure_names_and_literal_P_positive':counts(rows,t,exps,True)}
        rep['applications'][pop]=a
    for pi,ex,out,expected in PAPER_OR:
        r=indexed[pi][(ex,out)]
        odds=math.exp(r['beta'])
        rep['reported_OR_checks'].append({'population':POPS[pi],'exposure':ex,'outcome':out,'source_sheet':11+pi,
            'source_row':r['source_row'],'published_beta':r['beta'],'TEMR_P':r['p'],'exp_beta':odds,
            'article_OR':expected,'matches_two_decimal_rounding':round(odds,2)==expected})
    rep['OR_checks_matching']=sum(x['matches_two_decimal_rounding'] for x in rep['reported_OR_checks'])
    return rep


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    with a.output.open('x',encoding='utf-8') as f:json.dump(main(a.workbook),f,indent=2,allow_nan=False);f.write('\n')
