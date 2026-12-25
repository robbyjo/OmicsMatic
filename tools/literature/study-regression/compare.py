# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate P137 against the original public inputs and P128 against synthetic data."""
from pathlib import Path
from collections import Counter
import argparse
import csv
import hashlib
import json
import math
import subprocess
import study

GRID = ['--id','id','--response','AT','--terms',
        'prs,age,sex,education,e4,e2,ancestry,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10',
        '--factors','sex,ancestry','--references','sex=F,ancestry=g1','--baseline','neg_neg',
        '--score','prs','--grid','-2,-1,0,1,2','--stratify','sex']


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def compare(ref, actual, file, key, numeric, stats, errors, tag, tolerance):
    def rows(directory):
        data = table(directory/(file+'.tsv'))
        by_key = {tuple(float(r[k]) if k=='score' else r[k] for k in key): r for r in data}
        require(len(by_key)==len(data)>0,(file,key,'duplicate or empty'))
        return by_key
    a = rows(ref)
    b = rows(actual)
    require(a.keys()==b.keys(),(file,'keys differ'))
    stats[file] += len(a)
    for k,r in a.items():
        for field in numeric:
            u,v = float(r[field]),float(b[k][field])
            delta = abs(u-v)
            tol = tolerance.get(field,tolerance['default'])
            require(math.isfinite(delta) and delta<=tol,(tag,k,field,u,v,delta,tol))
            stats['numeric_cells'] += 1
            name = tag+'.'+field
            errors[name] = max(delta,errors.get(name,0))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--java',default='java')
    parser.add_argument('--rscript',default='Rscript')
    args = parser.parse_args()
    base = args.input.resolve(strict=True)
    study.verify(base)
    jar = args.jar.resolve(strict=True)
    root = args.out.resolve()
    root.mkdir()
    reference = root/'reference'
    subprocess.run([args.rscript,'--vanilla',Path(__file__).with_name('reference.R').resolve(),
                    base,reference],cwd=root,check=True)
    versions = (reference/'versions.txt').read_text().splitlines()
    def run(key,op,path,options,expected=0):
        dest = root/key
        p = subprocess.run([args.java,'-jar',jar,'study-regression',op,'--input',path,'--out',dest,
                            *options],cwd=root,text=True,capture_output=True)
        require(p.returncode==expected,(key,p.returncode,p.stderr))
        if expected:
            require(('SKIP3' if expected==3 else 'FAIL2') in (dest/'WARNINGS.md').read_text()
                    and not (dest/'coefficients.tsv').exists(),key)
        return dest

    stats = Counter()
    errors = {}
    models = {}
    beta = {'default':2e-8}
    for key,n,omitted,expected in [('wgs',495,0,['Patient=C518','Patient=C519']),
                                   ('ffpe',82,10,['Patient=C537','Patient=C550'])]:
        actual = run(key,'betareg',base/(key+'.txt'),['--profile',key])
        ref = reference/key
        compare(ref,actual,'coefficients',['component','term'],['estimate','se','z','p','lower','upper'],
                stats,errors,'beta',beta)
        compare(ref,actual,'estimates',['id','row'],['observed','fitted','precision'],stats,errors,'beta',beta)
        compare(ref,actual,'extremes',['position','term'],['estimate'],stats,errors,'beta',beta)
        compare(ref,actual,'fit',['rows','parameters'],['log_likelihood','aic'],stats,errors,'beta',beta)
        extrema = [r['term'] for r in table(actual/'extremes.tsv')]
        require(expected==extrema,key)
        require(len(table(actual/'estimates.tsv'))==n and len(table(actual/'excluded.tsv'))==omitted,key)
        models[key] = dict(complete=n,omitted=omitted,extrema=extrema,fit=table(actual/'fit.tsv')[0])
        if key=='wgs':
            tissue = next(r for r in table(actual/'coefficients.tsv') if r['term']=='TissueAdenoma')
            require(format(float(tissue['p']),'.3g')=='9.24e-08',tissue)
            models[key]['TissueAdenoma'] = tissue
        else:
            require('10' in (actual/'WARNINGS.md').read_text(),key)

    pooled = run('vgam','vgam',reference/'synthetic.tsv',GRID)
    require(len(table(pooled/'excluded.tsv'))==3,'synthetic exclusions')
    strata = table(pooled/'strata.tsv')
    require([r['level'] for r in strata]==['F','M'],'strata')
    for key in ['vgam','stratum-1','stratum-2']:
        actual = pooled if key=='vgam' else pooled/key
        ref = reference/key
        counts = table(actual/'observed.tsv')
        require(len(counts)==4,key)
        compare(ref,actual,'fit',['rows','parameters'],['log_likelihood','aic'],stats,errors,'nominal',{'default':1e-8})
        compare(ref,actual,'coefficients',['category','term'],['estimate','se','z','p','lower','upper'],
                stats,errors,'nominal',{'default':2e-6,'estimate':1e-9})
        final_se = {(r['category'],r['term']):float(r['se']) for r in table(ref/'information.tsv')}
        for r in table(actual/'coefficients.tsv'):
            delta = abs(float(r['se']) - final_se[r['category'],r['term']])
            require(delta<2e-9,(key,'information',delta))
            errors['nominal.final_se'] = max(delta,errors.get('nominal.final_se',0))
            stats['numeric_cells'] += 1
            stats['information'] += 1
        compare(ref,actual,'marginal',['score','category'],['probability','se','lower','upper'],
                stats,errors,'average',{'default':3e-8,'probability':1e-10})
        compare(ref,actual,'estimates',['row','id','observed','category'],['probability'],
                stats,errors,'nominal',{'default':1e-10})
        compare(ref,actual,'observed',['category'],['count','proportion'],
                stats,errors,'nominal',{'default':1e-12})
        margins = table(actual/'marginal.tsv')
        for score in [-2,-1,0,1,2]:
            total = sum(float(r['probability']) for r in margins if float(r['score'])==score)
            require(abs(total-1)<1e-12,(key,score,total))
        models[key] = dict(fit=table(actual/'fit.tsv')[0],observed=counts,margins=margins)
    run('absent','betareg',root/'missing.tsv',['--profile','wgs'],3)
    run('bad','vgam',reference/'synthetic.tsv',['absent' if x=='neg_neg' else x for x in GRID],2)
    report = dict(status='PASS',versions=versions,models=models,negative_controls=2,metrics=dict(stats),
                  max_absolute_errors=errors,reference_inputs={f.relative_to(reference).as_posix():
                  hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(reference.rglob('*.tsv'))})
    (root/'summary.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(versions,stats,errors)


if __name__ == '__main__':
    main()
