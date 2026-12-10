"""Compare the published P212 APEX lead table to author-released marginal and isolated estimates."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

NS = {'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
NAMESPACE = '{'+NS['m']+'}'
GENE = 'ENSG00000156463'
S2 = 'SuppTable2_SkeleMuscleLeadVariants_hg38.txt'
S3 = 'SuppTable3_SkeleMuscleLeadVariants_hg19.txt'
BOOK = '1-s2.0-S0002929725003593-mmc2.xlsx'
RANK = 'Signal number for eGene (Current:Total)'


def tsv(path):
    opener = gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def workbook(path):
    """Return explicit cell values, preserving the precision in the publisher's XML."""
    out = {}
    with zipfile.ZipFile(path) as z:
        ss=[''.join(x.text or '' for x in si.iter(NAMESPACE+'t')) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        names=[s.attrib['name'] for s in ET.fromstring(z.read('xl/workbook.xml')).findall('.//m:sheet',NS)]
        for name in ('S2','S3','S4'):
            idx=names.index(name)+1
            with z.open(f'xl/worksheets/sheet{idx}.xml') as sheet:
                rows=[]
                for _,r in ET.iterparse(sheet,events=['end']):
                    if r.tag!=NAMESPACE+'row':continue
                    data={}
                    for cell in r.findall('m:c',NS):
                        v=cell.find('m:v',NS)
                        if v is None:continue
                        col=re.sub(r'\d','',cell.attrib['r'])
                        data[col]=ss[int(v.text)] if cell.get('t')=='s' else v.text
                    if data:rows.append(data)
                    r.clear()
                out[name]=rows
    return out


def key(row):
    return row['Gene'],'_'.join([row['Chr'],row['Position'],*sorted([row['EA'],row['NEA']])])


def n(x):
    try:y=float(x)
    except (ValueError,TypeError):return None
    return y if math.isfinite(y) else None


def stats(pairs):
    result={'field_pairs':len(pairs)}
    valid=[(a,b) for a,b in pairs if a is not None and b is not None]
    result['both_missing']=sum(a is None and b is None for a,b in pairs)
    result['only_supplement_missing']=sum(a is None and b is not None for a,b in pairs)
    result['only_archive_missing']=sum(a is not None and b is None for a,b in pairs)
    result['finite_pairs']=len(valid)
    if valid:
        err=sorted(abs(a-b) for a,b in valid)
        rel=sorted(abs(a-b)/max(abs(a),abs(b),1e-300) for a,b in valid)
        result.update({'identical_values':sum(a==b for a,b in valid),'opposite_sign':sum(a*b<0 for a,b in valid),
             'relative_error_le_1e-5':sum(d<=1e-5 for d in rel),'median_relative_error':rel[len(rel)//2],
             'p95_relative_error':rel[int(.95*(len(rel)-1))],'maximum_relative_error':rel[-1],'maximum_absolute_error':err[-1]})
    return result


def group(rank,total):
    if total==1:return 'single'
    return 'first_of_multiple' if rank==1 else ('secondary' if rank==2 else 'third_or_later')

def compare(src,sel,single_export=None):
    book=workbook(src/BOOK)
    lead=tsv(src/S2)
    lookup={key(r):r for r in lead}
    joint={}
    for r in book['S2']:
        if not r.get('B','').startswith('ENSG'):continue
        k=(r['B'],'_'.join([r['C'],r['D'],*sorted((r['E'],r['F']))]))
        if k in joint:raise ValueError('Repeated workbook lead')
        joint[k]=r
    if len(lookup)!=18818 or set(lookup)!=set(joint):raise ValueError('Inconsistent lead keys')
    builds=tsv(src/S3)
    rs={(r['Gene'],r[RANK]):r['Lead_rsID'] for r in builds}
    lead_rank={(r['Gene'],r[RANK]) for r in lead}
    datasets={s:tsv(sel/(s+'-all-lead-variants.tsv.gz')) for s in ('marginal','isolated')}
    rep={'gene_signals':len(lead),'eGenes':len({k[0] for k in lookup}),'hg19_leads':len(builds),
         'hg19_eGenes':len(set(r['Gene'] for r in builds)),
         'hg38_gene_rank_keys_absent_hg19':len(lead_rank-set(rs)),'hg19_gene_rank_keys_absent_hg38':len(set(rs)-lead_rank),
         'rank_counts':dict(sorted(Counter(int(r[RANK].split(':')[0]) for r in lead).items())),
         'cohort_inclusion':dict(Counter(r['K'] for r in joint.values())),
         'final_joint_p_above_selection_threshold':sum((n(r['J']) or 0)>1e-5 for r in joint.values()),
         'final_joint_p_missing':sum(n(r['J']) is None for r in joint.values()),'published_comparisons':{}}
    lookup_by_data={}
    fig=[]
    for name,records in datasets.items():
        by={(r['gene'],r['SNP_hg38']):r for r in records}
        if len(by)!=len(records):raise ValueError('Ambiguous archive keys')
        lookup_by_data[name]=by
        pairs=defaultdict(lambda:defaultdict(list)); count=Counter()
        for k,j in joint.items():
            r=by.get(k)
            if r is None:continue
            if j['E']==r['EA'] and j['F']==r['NEA']:orient=1
            elif j['E']==r['NEA'] and j['F']==r['EA']:orient=-1
            else:raise ValueError('Incompatible alleles '+str(k))
            count['same_effect_allele' if orient==1 else 'reversed_effect_allele']+=1
            rank,total=map(int,j['L'].split(':'))
            if name=='isolated' and r['lead_SNP_hg38']!=('NA' if total==1 else k[1]):
                raise ValueError('Unexpected isolated lead label '+str(k))
            for field,column in [('beta','H'),('se','I'),('pval','J')]:
                a,b=n(j[column]),n(r[field])
                if b is not None and field=='beta':b*=orient
                for cat in ('all',group(rank,total)):pairs[cat][field].append((a,b))
        rep['published_comparisons'][name]={'joined':len(set(by)&set(joint)),'missing':len(set(joint)-set(by)),
            'unexpected':len(set(by)-set(joint)),**count,
            'supplement_S2_vs_archive':{cat:{k:stats(v) for k,v in fields.items()} for cat,fields in pairs.items()}}
    if single_export:
        with single_export.open('x',encoding='utf-8',newline='') as f:
            writer=csv.writer(f,delimiter='\t',lineterminator='\n')
            writer.writerow(['studies','beta','se','joint','marginal','isolated'])
            for k,j in joint.items():
                if j['L']=='1:01':
                    writer.writerow([j['K'],j['H'],j['I'],j['J'],lookup_by_data['marginal'][k]['pval'],lookup_by_data['isolated'][k]['pval']])
    sentinels=[r for r in datasets['isolated'] if n(r['beta'])==0 and n(r['se'])==0 and n(r['pval'])==1]
    rep['isolated_zero_beta_zero_se_p_one']={'count':len(sentinels),'source_values_preserved':True,
        'keys':[[r['gene'],r['SNP_hg38']] for r in sentinels]}
    for k,j in joint.items():
        if k[0]!=GENE:continue
        fig.append({'gene':j['A'],'rank':j['L'],'rsid_hg19_by_gene_and_rank':rs[(k[0],j['L'])],'variant':k[1],
            'effect_allele':j['E'],'supplement_joint':{'beta':n(j['H']),'se':n(j['I']),'pval':n(j['J'])},
            **{nm:{f:n(srcs[k][f]) for f in ('beta','se','pval')} for nm,srcs in lookup_by_data.items()}})
    region={k:tsv(sel/(k+'-SH3RF2.tsv.gz')) for k in datasets}
    blocks=defaultdict(list)
    for r in region['isolated']:blocks[r['lead_SNP_hg38']].append(r)
    ranks={}
    marginal_ids={r["SNP_hg38"] for r in region["marginal"]}
    for s,rr in blocks.items():
        values=[n(r['pval']) for r in rr if n(r['pval']) is not None]
        own=n(next(x['pval'] for x in rr if x['SNP_hg38']==s))
        ranks[s]={'tested':len(rr),'distinct_variants':len({r['SNP_hg38'] for r in rr}),
                  'minimum_finite_p':min(values),'own_lead_rank_by_p':1+sum(p<own for p in values),
                  'marginal_only_variants':sorted(marginal_ids-{r['SNP_hg38'] for r in rr}),
                  'isolated_only_variants':sorted({r['SNP_hg38'] for r in rr}-marginal_ids)}
    rep['figure2']={'gene':GENE,'label':'SH3RF2','signals':sorted(fig,key=lambda x:x['rank']),
        'complete_marginal_region_rows':len(region['marginal']),'complete_isolated_region_rows':len(region['isolated']),
        'blocks':ranks,'S4_expression_increasing_allele':book['S4'][3],
        'S4_effect_allele_frequencies':[{c:v for c,v in r.items() if c in 'ABCDE'} for r in book['S4'][4:7]]}
    return rep

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for field in ('source','selected','output'):p.add_argument(field,type=Path)
    p.add_argument("--single-export",type=Path)
    a=p.parse_args();report=compare(a.source,a.selected,a.single_export)
    with a.output.open('x',encoding='utf-8') as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
