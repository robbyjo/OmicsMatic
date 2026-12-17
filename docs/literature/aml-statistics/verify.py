"""Check the categorical comparisons of AML R006 supplementary tables 10, 11 and 13."""
import argparse
import csv
from decimal import Decimal
import hashlib
import io
import json
from math import comb
from pathlib import Path
import re
import subprocess
import tempfile
import urllib.request

from openpyxl import load_workbook

SOURCE = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx'
PIN = '5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06'


def check(ok, text):
    if not ok:
        raise ValueError(text)


def read_counts():
    with urllib.request.urlopen(SOURCE,timeout=90) as response:
        b = response.read(48704)
    check(hashlib.sha256(b).hexdigest()==PIN, "Different supplement. Review the new edition.")
    book = load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    result = []
    try:
        for table,group in [(10,'NPM1'),(11,'NRAS'),(13,'IDH1/2')]:
            ws = book.worksheets[table-1]
            rows = list(ws.values)
            check(rows[0][0].startswith('Supplementary Table '+str(table)+'.'), 'unexpected table')
            check('two-sided Fisher' in rows[-2][0],'check the statistical footnote')
            columns = [1,2,4]
            names = ['B','C','E']
            n = [int(re.search(r'n=(\d+)',rows[3][i]).group(1)) for i in columns]
            for j,row in enumerate(rows[5:],6):
                if row[0] not in ('Early death, n (%)','Complete remission, n (%)','Relapse, n (%)'):
                    continue
                counts = [int(row[c].split()[0]) for c in columns]
                denom = cr if row[0].startswith('Relapse') else n
                if row[0].startswith('Complete remission'):
                    cr = counts
                for i,k,c in ((0,1,3),(0,2,5),(1,2,6)):
                    a,b,c1,d = counts[i],denom[i]-counts[i],counts[k],denom[k]-counts[k]
                    check(min(a,b,c1,d)>=0,'invalid cell count')
                    result.append(dict(table=table, group=group, row=j, comparison=names[i]+':'+names[k],
                                       endpoint=row[0].split(',')[0], counts=[a,b,c1,d], printed=str(row[c]),
                                       number_format=ws.cell(j,c+1).number_format))
    finally:
        book.close()
    check(len(result)==24,'expected exactly 24 original comparisons')
    return result


def exact(a,b,c,d):
    # Equal margins give a common denominator. Compare integer weights before division.
    total = a+b+c+d
    weight = lambda x: comb(a+c,x)*comb(b+d,a+b-x)
    observed = weight(a)
    numerator = sum(weight(i) for i in range(max(0,a-d),min(a+c,a+b)+1) if weight(i)<=observed)
    return numerator/comb(total,a+b)


def matches(text, p):
    if text.startswith('<'):
        return p<float(text[1:])
    # Excel sometimes stores 0.30 as 0.3. Require at least two decimal places.
    places=max(2,-Decimal(text).as_tuple().exponent)
    return abs(float(text)-p)<=0.5*10**(-places)+1e-14


def compare(java,jar,work):
    targets=read_counts()
    file=work/'tables.tsv'
    file.write_text('A\tB\tC\tD\n'+''.join('\t'.join(map(str,r['counts']))+'\n' for r in targets))
    out=work/'computed'
    subprocess.run([java,'-jar',jar,'study-stats','fisher','--input',file,'--counts','A,B,C,D',
                    '--out',out,'--no-config','--no-log'],cwd=work,timeout=60,check=True)
    with (out/'results.tsv').open(encoding='utf8',newline='') as f:
        observed=list(csv.DictReader(f,delimiter='\t'))
    check(len(observed)==len(targets),'wrong number of tests')
    for j,(row,obs) in enumerate(zip(targets,observed),1):
        check(int(obs['row'])==j and [int(obs[c]) for c in 'abcd']==row['counts'],'table changed')
        p=exact(*row['counts'])
        val=float(obs['p'])
        check(abs(p-val)<=1e-11,'exact-test discrepancy')
        row.update(java_p=val,reference_p=p,reported_match=matches(row['printed'],val))
    with jar.open('rb') as f:
        h=hashlib.sha256()
        for data in iter(lambda:f.read(1024*1024),b''):
            h.update(data)
    return dict(jar_sha256=h.hexdigest(),url=SOURCE,source_sha256=PIN,
                compared=len(targets),printed_matches=sum(r['reported_match'] for r in targets),
                max_absolute_error=max(abs(r['java_p']-r['reference_p']) for r in targets),
                rows=targets,statistical_package_attribution='unresolved')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('java','jar','out'):
        parser.add_argument('--'+name,type=lambda p:Path(p).absolute(),required=True)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        report=compare(args.java,args.jar,Path(temp))
    with args.out.open('x',encoding='utf8') as f:
        json.dump(report,f,indent=2)
        f.write('\n')
    print('Exact arithmetic checks',report['compared'],'matching published values',report['printed_matches'])
    for r in report['rows']:
        if not r['reported_match']:
            print('WARNING',r['table'],r['row'],r['comparison'],r['printed'],r['java_p'])
