"""Verify each original Apex2R result and each imported score/matrix element on the public GEUVADIS benchmark."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def indexed(data,fields):
    keyed={tuple(r[f] for f in fields):r for r in data}
    if len(keyed)!=len(data):raise ValueError('Repeated comparison key')
    return keyed


def compare(direct,packaged,jar):
    report={'runtime':'Apex2R','source_commit':'c8ff6b38b202919c34df41bc94809e96fee857ff',
        'jar_sha256':digest(jar),'cohort_inputs':'Two GRCh38 GEUVADIS partitions from original APEX 2021 binary, 445 public donors',
        'source_study_roles':'P212 names Apex2R but gives no historical release or helper model','isolated':{}}
    for model in ('homogeneous','heterogeneous'):
        src=direct/(model+'.tsv'); target=packaged/model/'isolated.tsv'
        keys=('gene','held_out','variant');expected=indexed(rows(src),keys);actual=indexed(rows(target),keys)
        if set(expected)!=set(actual):raise ValueError('Incorrect keyed result rows for '+model)
        fields=['U','V','S','beta','se','df','pvalue']
        deltas={f:max(abs(float(x[f])-float(expected[k][f])) for k,x in actual.items()) for f in fields}
        if max(deltas.values())!=0:raise ValueError('Packaged values differ from direct original: '+str(deltas))
        special=[list(k) for k,x in actual.items() if x['status']!='OK']
        if len(special)!=1:raise ValueError('Unexpected original sentinel count')
        status=json.loads((target.parent/'analysis-status.json').read_bytes())
        warnings=(target.parent/'WARNINGS.md').read_text()
        if status.get('exit_code')!=0 or status.get('status')!='completed-with-warnings' or 'sentinel' not in warnings.lower():
            raise ValueError('The packaged run did not surface the original sentinel')
        report['isolated'][model]={'run_status':status,'warned_about_sentinel':True,'keyed_rows':len(actual),'genes':len({k[0] for k in actual}),
            'held_out_signals':len({k[:2] for k in actual}),'exact_numeric_fields':fields,
            'max_absolute_difference':deltas,'original_sentinels':special,'source_direct_sha256':digest(src),'packaged_sha256':digest(target)}
    return report


def compare_import(direct,package,report):
    sc=indexed(rows(package/'scores.tsv'),('gene','study','variant'))
    cv=indexed(rows(package/'covariance.tsv'),('gene','study','variant1','variant2'))
    groups=rows(package/'import-summary.tsv')
    expected=set();expected_cv=set();max_delta=0.
    for group in groups:
        g,s=group['gene'],group['study'];p=direct/('full-'+g+'-'+s)
        vector=rows(Path(str(p)+'-Xty.tsv'));matrix=rows(Path(str(p)+'-XtX.tsv'));scalar,=rows(Path(str(p)+'-scalars.tsv'))
        vv=[x['variant'] for x in vector];convert=lambda v:v.replace('_',':')
        if [r[''] for r in matrix]!=vv:raise ValueError('Direct matrix order')
        if int(group['variants'])!=len(vv) or int(group['covariances'])!=len(vv)*(len(vv)-1)//2:raise ValueError('Counts')
        for i,v in enumerate(vv):
            k=(g,s,convert(v));expected.add(k);sr=sc[k]
            if sr['build']!='GRCh38':raise ValueError('Build label')
            wanted={'n':float(scalar['n_samples']),'null_df':float(scalar['n_samples'])-float(scalar['n_covariates']),
                    'null_rss':float(scalar['yty']),'score':float(vector[i]['Xty']),'variance':float(matrix[i][v])}
            for f,value in wanted.items():max_delta=max(max_delta,abs(float(sr[f])-value))
            for j in range(i+1,len(vv)):
                a,b=convert(v),convert(vv[j]);k=(g,s,a,b)
                if k not in cv:k=(g,s,b,a)
                expected_cv.add(k)
                max_delta=max(max_delta,abs(float(cv[k]['covariance'])-float(matrix[i][vv[j]])))
    if set(sc)!=expected or set(cv)!=expected_cv or max_delta!=0:raise ValueError('Incomplete or discordant import')
    report['import']={'gene_study_groups':len(groups),'score_rows':len(sc),'off_diagonal_covariances':len(cv),
        'max_absolute_difference_against_direct_original':max_delta,'source_path':'sumStats$getSuffStats per cohort before pooling',
        'packaged_sha256':{f:digest(package/f) for f in ('scores.tsv','covariance.tsv','import-summary.tsv')}}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('direct','packaged','jar','output'):p.add_argument(name,type=Path)
    a=p.parse_args();receipt=compare(a.direct,a.packaged,a.jar);compare_import(a.direct,a.packaged/'import',receipt)
    with a.output.open('x') as f:json.dump(receipt,f,indent=2,allow_nan=False);f.write('\n')
