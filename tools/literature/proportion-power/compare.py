# SPDX-License-Identifier: GPL-3.0-or-later
"""Run in a new directory with CRAN pwr 1.3-0 available to Rscript."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from study import cases

def table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def check(ok, message):
    if not ok:
        raise ValueError(message)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--java',default='java')
    parser.add_argument('--rscript',default='Rscript')
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    root = args.out.resolve()
    ref = root/'reference'
    jar = args.jar.resolve(strict=True)
    root.mkdir()
    subprocess.run([args.rscript,'--vanilla',Path(__file__).with_name('reference.R').resolve(),ref],check=True)
    metrics = collections.Counter()
    differences = {}
    def run(case, command, data, more=(), code=0):
        dest = root/('java-'+case)
        proc = subprocess.run([args.java,'-jar',jar,*command,'--input',data,'--out',dest,
                               *more], cwd=root, capture_output=True, text=True)
        check(proc.returncode==code,(case,proc.returncode,proc.stdout,proc.stderr))
        if code:
            text = (dest/'WARNINGS.md').read_text(encoding='utf8')
            check(('SKIP3' if code==3 else 'FAIL2') in text and not (dest/'power.tsv').exists()
                  and not (dest/'results.tsv').exists(),(case,text))
        return dest

    def compare(kind, expected, actual):
        check(len(expected)==len(actual)>0,(kind,len(expected),len(actual)))
        metrics[kind] += len(expected)
        for i,(want,got) in enumerate(zip(expected,actual)):
            for col,v in want.items():
                u = got[col]
                info = (kind,i,col,v,u,want)
                if col in {'id','test','solved','alternative','corrected','group','group1','group2','adjust'} or v=='NA':
                    check(v==u,info)
                    continue
                delta = abs(float(v)-float(u))
                inverse = kind=='power' and want['solved'] not in {'power','effect.size'}
                tag = 'inverse' if inverse and col in {'value','recomputed_power'} else kind
                tolerance = 1.4e-4 if tag=='inverse' else 2e-9 if kind=='power' else 2e-11
                if col=='ceiling':
                    tolerance = 0
                check(math.isfinite(delta) and delta <= tolerance,info)
                differences[tag] = max(differences.get(tag,0),delta)
                metrics['numeric_cells'] += 1

    pwr = run('power',['pwr'],ref/'designs.tsv')
    reference = table(ref/'power-ref.tsv')
    check(len(reference)==74,'Expected 74 pwr rows')
    compare('power',reference,table(pwr/'power.tsv'))
    for name,options in cases(ref,args.rscript):
        source = ref/name
        result = run(name,['r-stats','prop-test'],source/'input.tsv',options)
        for kind in ['results','estimates','pairwise']:
            file = kind+'.tsv'
            if (source/file).exists():
                compare(kind,table(source/file),table(result/file))
        if name=='default':
            published = next(r for r in table(result/'results.tsv') if r['test']=='P011')
            check(format(float(published['p']),'.3g')=='0.000892',published)
            check('zero expected cell' in (result/'WARNINGS.md').read_text(encoding='utf8'),name)
    for label,cmd,bad in [('design',['pwr'],'id\ttest\tn\td\tpower\nt1\tt\t18\t.25\t\nt2\tt\t4\t.2\t.8\n'),
                          ('count',['r-stats','prop-test'],'group\tsuccesses\ttrials\nA\t4\t3\n')]:
        path = root/(label+'.tsv')
        run(label+'-missing',cmd,path,code=3)
        path.write_text(bad,encoding='utf-8')
        run(label+'-invalid',cmd,path,code=2)
    summary = dict(status='PASS',metrics=dict(metrics),maximum_absolute_errors=differences,
                   pwr_solved=dict(collections.Counter(r['solved'] for r in reference)),
                   P011=published,negative_controls=4,
                   reference_inputs={p.relative_to(ref).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                                     for p in sorted(ref.rglob('*.tsv'))})
    (root/'summary.json').write_text(json.dumps(summary,indent=2)+'\n', encoding='utf8')
    print('PASS',metrics,differences)

if __name__ == '__main__':
    main()
