#!/usr/bin/env python3
"""Compare native associations to genuine PEACOK and R fisher.test on matched public inputs."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from collections import Counter
from pathlib import Path


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def num(value):
    return float('nan') if value in ('', 'NA') else float(value)


def close_pair(source, project):
    a,b=map(num,(source,project))
    if math.isnan(a) and math.isnan(b) or a==b:
        return 0.,0.
    if not (math.isfinite(a) and math.isfinite(b)):
        raise ValueError('Undefined/nonfinite status mismatch')
    delta=abs(a-b)
    return delta,delta/max(abs(a),abs(b),1e-300)


def run(jar, direct, output):
    output.mkdir()
    def invoke(action, name, args):
        cmd=['java','-Xmx1536m','-jar',str(jar),'peacok',action,*args,'--out',str(output/name),'--no-log','--no-config']
        subprocess.run(cmd,check=True)
    for y in ('age','expression1000'):
        for by in ('all','lineage'):
            invoke('quantitative',y+'-'+by,['--input',str(direct/'sample.tsv'),'--phenotype',y,'--genotypes',
                    'BCR_ABL,t922,t411','--covariates','sex_male']+([] if by=='all' else ['--stratum','lineage']))
    for prefix in ('all','r041'):
        invoke('fisher',prefix+'-fisher',['--counts',str(direct/(prefix+'-counts.tsv'))])


def compare(jar, direct, output):
    qrows=[]
    for y in ('age','expression1000'):
        for by in ('all','lineage'):
            qrows.extend(rows(output/(y+'-'+by)/'associations.tsv'))
    def keys(r):
        return r['stratum'],r['genotype'],r['phenotype']
    lookup={keys(r):r for r in qrows}
    oracle=rows(direct/'stock-quantitative.tsv')
    assert len(qrows)==len(lookup)==len(oracle)==18
    maxima=Counter(); defined=0; full_count_differs=0
    for x in oracle:
        y=lookup[keys(x)]
        for old,new in [('nSamples','n_samples'),('nCases','n_carriers'),('nControls','n_noncarriers'),('n_fit','n_fit')]:
            assert int(x[old])==int(y[new])
        if x['nSamples']!=x['n_fit']:full_count_differs+=1
        if x['beta']=='NA':
            assert y['status']=='GENOTYPE_ALIASED'
        else:
            assert y['status']=='ESTIMATED'
            defined+=1
        for old,new in [('MedCases','median_carriers'),('MedControls','median_noncarriers'),('beta','beta'),
                        ('se','se'),('p','p_value'),('lower','lower_95'),('upper','upper_95')]:
            absolute,_=close_pair(x[old],y[new])
            maxima[new]=max(maxima[new],absolute)
    assert defined==12 and max(maxima.values())<1e-9
    result={'jar_sha256':hashlib.file_digest(jar.open('rb'),'sha256').hexdigest(),
            'original_quantitative':'PEACOK 1.0.7 run.continuous; R lm and confint.lm',
            'quantitative':{'source_samples':128,'fits_checked':len(lookup),'estimable':defined,
                'unestimable_genotype':len(lookup)-defined,'positive_genotype_counts_checked':len(oracle),
                'nSamples_differs_from_fit_rows_in':full_count_differs,'max_abs_error':dict(maxima)}}
    numeric_fields=[('p','fisher_p'),('conditional_odds','conditional_odds_ratio'),('lower','conditional_ci_lower'),('upper','conditional_ci_upper')]
    for stem in ('all','r041'):
        direct_rows=rows(direct/('stock-'+stem+'-fisher.tsv')); java_rows=rows(output/(stem+'-fisher')/'associations.tsv')
        assert len(direct_rows)==len(java_rows)
        by_sheet={}
        for x,y in zip(direct_rows,java_rows):
            assert all(x[k]==y[k] for k in ('case_carrier','case_noncarrier','control_carrier','control_noncarrier'))
            group=x.get('sheet','ALL')
            if 'sheet' in x:assert (x['sheet'],x['source_row'])==(y['sheet'],y['source_row'])
            else:assert (x['stratum'],x['genotype'])==(y['stratum'],y['genotype'])
            stats=by_sheet.setdefault(group,{'rows':0,'max_relative_error_R':Counter(),'max_absolute_error_R':Counter(),
                                              'published_matches':Counter(),'max_abs_log10_p_difference':0.})
            stats['rows']+=1
            for old,new in numeric_fields:
                a,rel=close_pair(x[old],y[new]);stats['max_relative_error_R'][old]=max(stats['max_relative_error_R'][old],rel)
                stats['max_absolute_error_R'][old]=max(stats['max_absolute_error_R'][old],a)
            if 'published_p' not in x:continue
            p,reported=float(y['fisher_p']),float(x['published_p'])
            digits=4 if group.startswith('S14') else 3
            precision=10**(math.floor(math.log10(reported))-digits+1)
            counts=stats['published_matches']
            counts['p_direct_significant_figures']+=float(format(p,'.%dg'%digits))==reported
            counts['p_within_0.55_units_of_reported_significant_digit']+=abs(p-reported)<=.55*precision
            stats['max_abs_log10_p_difference']=max(stats['max_abs_log10_p_difference'],abs(math.log10(p)-math.log10(reported)))
            counts['cross_product_odds_within_reported_rounding']+=abs(float(y['cross_product_odds_ratio'])-float(x['published_or']))<=.00005001
            if x['published_lower']!='NA':
                # Very large printed upper limits have only three decimal places.
                upper_radius=.00050001 if float(x['published_upper'])>=100000 else .00005001
                counts['cross_product_log_Wald_lower_within_reported_rounding']+=abs(float(y['cross_product_ci_lower'])-float(x['published_lower']))<=.00005001
                counts['cross_product_log_Wald_upper_within_reported_rounding']+=abs(float(y['cross_product_ci_upper'])-float(x['published_upper']))<=upper_radius
        result[stem+'_fisher']=by_sheet
    for group in [*result['all_fisher'].values(),*result['r041_fisher'].values()]:
        assert max(group['max_relative_error_R'].values())<5e-12
    assert sum(s['rows'] for s in result['r041_fisher'].values())==6637
    expected={'S4_binary_variant_level':(189,183),'S14_binary_CNV_gene_level':(4174,4174),'S18_binary_CNVPTV_gene_level':(2274,2165)}
    for name,(total,p_matches) in expected.items():
        s=result['r041_fisher'][name]
        matches=s['published_matches']
        assert s['rows']==total and matches['p_direct_significant_figures']==p_matches
        assert matches['cross_product_odds_within_reported_rounding']==total
        assert matches['p_within_0.55_units_of_reported_significant_digit']==total
        if name.startswith('S18'):
            assert matches['cross_product_log_Wald_lower_within_reported_rounding']==total
            assert matches['cross_product_log_Wald_upper_within_reported_rounding']==total
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('operation',choices=['run','compare'])
    for arg in ['jar','direct','output']:parser.add_argument(arg,type=Path)
    args=parser.parse_args()
    globals()[args.operation](args.jar,args.direct,args.output)
