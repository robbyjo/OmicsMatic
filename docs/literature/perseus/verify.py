"""Compare the packaged Perseus numerical workflows with independent calculations.
Run with Python 3.14, NumPy, SciPy, openpyxl, Rscript and PowerShell. See ../perseus.md.
"""
import argparse
import collections
import csv
import hashlib
import io
import json
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import urllib.request as req
import zlib
from pathlib import Path
import numpy as np
import scipy
from scipy import stats
import openpyxl

HERE = Path(__file__).resolve().parent
DIA = 'https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/'
TMT = 'https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/'
FIGURE = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(url, sha, member=False):
    # An optional checksum-pinned local copy also supports disconnected test runs.
    local = {
        DIA+'sample_info.gif':'key.gif', DIA+'540_proteome_report_pg_matrix.tsv':'p020.tsv',
        TMT+'TMT-composition.rtf':'TMT.rtf', TMT+'MQ_txt.zip':'p144.tsv', FIGURE:'p144.xlsx'
    }
    path = source / local[url]
    if path.is_file():
        data = path.read_bytes()
        assert digest(data)==sha, path
        return data
    headers = {'Range': 'bytes=804471545-808102962'} if member else {}
    with req.urlopen(req.Request(url, headers=headers), timeout=150) as response:
        assert response.status == (206 if member else 200)
        data = response.read(32_000_000)
    if member:
        n, m = struct.unpack_from('<HH', data, 26)
        assert data[:4] == b'PK\x03\x04' and data[30:30+n].endswith(b'proteinGroups.txt')
        pos = 30 + n + m
        data = zlib.decompress(data[pos:pos+3631017], -15)
        assert len(data) == 12137912 and zlib.crc32(data) == 0x70ee4e0e
    assert digest(data) == sha, url
    return data


def write(path, header, records):
    with path.open('x', encoding='utf8', newline='') as dest:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(records)
    return path


def read(path):
    with path.open(encoding='utf8', newline='') as src:
        return list(csv.DictReader(src, delimiter='\t'))


def near(x, y, atol=1e-9):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    assert x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    np.testing.assert_allclose(x, y, atol=atol, rtol=2e-10)
    return float(np.max(np.abs(x-y)))


def execute(options, dest, tool, mode, matrix, design, *flags):
    cmd = [options.java,'-jar',options.jar,tool,mode,'--input',matrix,'--design',design,
           '--out',dest,'--no-log','--no-config',*flags]
    subprocess.run(cmd, check=True, timeout=360)
    assert json.loads((dest/'analysis-status.json').read_text())['exit_code'] == 0
    return dest


def ibaq(options, root):
    base = root/'p230'
    receipt = root/'ibaq.json'
    subprocess.run([sys.executable,'-I','-B',HERE.parent/'protein-groups'/'verify.py','--java',options.java,
                    '--jar',options.jar,'--work',base,'--rscript',options.rscript,'--source',options.source,
                    '--receipt',receipt],check=True,timeout=150)
    # Existing verifier compares the prepared matrix with the pinned R MinDet implementation.
    table = read(base/'ibaq'/'matrix.tsv')
    design = read(base/'groups.tsv')
    ids = [r['protein_id'] for r in table]
    groups = list(dict.fromkeys(r['group'] for r in design))
    assert len(table)==168 and groups[0]=='WT' and len(groups)==5
    values = {g:np.array([[float(r[s['sample']]) for s in design if s['group']==g] for r in table]) for g in groups}
    report = {}
    for variance in ('pooled','welch'):
        dest = execute(options,root/variance,'perseus','ibaq',base/'ibaq'/'matrix.tsv',base/'groups.tsv',
                       '--reference','WT','--variance',variance)
        rows = read(dest/'results.tsv')
        assert len(rows)==672
        errors, hits = [], set()
        for g in groups[1:]:
            sub = [r for r in rows if r['group']==g and r['reference']=='WT']
            assert [r['protein_id'] for r in sub] == ids
            a,b = values[g],values['WT']
            t = stats.ttest_ind(a,b,equal_var=variance=='pooled',axis=1)
            delta = np.mean(a,axis=1)-np.mean(b,axis=1)
            passed = (np.abs(delta)>=np.log2(1.5)) & (t.pvalue<0.05)
            assert np.array_equal(passed,[r['pass']=='true' for r in sub])
            for k,expected in [('difference',delta),('df',t.df),('t',t.statistic),('p',t.pvalue)]:
                errors.append(near([r[k] for r in sub],expected))
            hits.update((g,int(i)) for i in np.flatnonzero(passed))
        report[variance] = dict(contrasts=len(rows),passing=len(hits),max_error=max(errors))
        if variance=='pooled':
            first = hits
        else:
            report['different_decisions'] = len(first ^ hits)
    return report


def scores(x, sizes, s0):
    parts = np.split(x,np.cumsum(sizes)[:-1],axis=1)
    n,k = x.shape[1],len(parts)
    within = sum(np.var(v,axis=1)*v.shape[1] for v in parts)
    if k==2:
        delta = parts[0].mean(axis=1)-parts[1].mean(axis=1)
        se = np.sqrt(within/(n-2)*sum(1/z for z in sizes))
        with np.errstate(invalid='ignore',divide='ignore'):
            t = np.where(within==0,0,delta/se)
            shifted = np.where(within==0,0,delta/(se+s0))
        return t,2*stats.t.sf(abs(t),n-2),shifted,2*stats.t.sf(abs(shifted),n-2)
    between = sum(v.shape[1]*(v.mean(axis=1)-x.mean(axis=1))**2 for v in parts)
    g = stats.gmean(sizes)**2
    with np.errstate(invalid='ignore',divide='ignore'):
        f = np.where(within==0,0,(between/(k-1))/(within/(n-k)))
        shifted = np.where(within==0,0,(n*between/g)/(np.sqrt(n*(k-1)*within/(g*(n-k)))+s0)**2)
    return f,stats.f.sf(f,k-1,n-k),shifted,stats.f.sf(shifted,k-1,n-k)


def compare(dest,x,ids,sizes,s0,orders):
    rows = read(dest/'results.tsv')
    assert [r['protein_id'] for r in rows] == ids
    t,p,shift,tails = scores(x,sizes,s0)
    errors = [near([r[k] for r in rows],v) for k,v in
              [('statistic',t),('p',p),('statistic_s0',shift),('p_s0',tails)]]
    ranked = np.sort(tails)
    null = np.concatenate([scores(x[:,order],sizes,s0)[3] for order in orders])
    null.sort()
    freq = np.searchsorted(null,tails,side='right')
    q = np.minimum(1.,freq/(len(orders)*np.searchsorted(ranked,tails,side='right')))
    cutoff = np.max(tails[q<=0.05],initial=-1.)
    java = np.array([float(r['q']) for r in rows])
    calls = np.array([r['pass']=='true' for r in rows])
    changed = int(np.count_nonzero(calls != (tails<=cutoff)))
    return dict(rows=len(rows),max_test_error=max(errors),passing=int(calls.sum()),
                reference_passing=int((tails<=cutoff).sum()),different_calls=changed,
                different_q=int(np.count_nonzero(abs(java-q)>1e-10)),max_q_error=float(np.max(abs(java-q))))


def dia(options, root, gaussian, orders):
    fetch(DIA+'sample_info.gif','6aaf548094ae95d3f29397727932883b9cb7372e10928e10d421eee5f83d34b8')
    data = fetch(DIA+'540_proteome_report_pg_matrix.tsv','d4bdec011b39f21612622911d0fc82b09282cc00f7a6efd59fd328e23f1bda9a')
    lines = list(csv.reader(io.StringIO(data.decode()),delimiter='\t',quoting=csv.QUOTE_NONE))
    names = [re.search(r'_(\d+)\.raw$',s)[1] for s in lines[0][5:]]
    assert names == '19 20 21 22 23 24 25 26 27 30 31'.split()
    assert len({r[0] for r in lines[1:]}) == len(lines)-1 == 7118
    # Order in sample_info.gif, restricted to available columns. Run 33 is absent.
    groups = ['CTR']*3+['TMX']*3+['STS']*3+['STS_TMX']*2
    design = write(root/'dia-design.tsv',['sample','group'],zip(names,groups))
    table = write(root/'dia.tsv',['protein_id',*names],([str(i),*r[5:]] for i,r in enumerate(lines[1:])))
    z = np.array([[float(v) if v else np.nan for v in r[5:]] for r in lines[1:]])
    z[z==0]=np.nan
    z = np.log2(z)
    keep = np.any([np.isfinite(s).all(axis=1) for s in np.split(z,[3,6,9],axis=1)],axis=0)
    ids = list(map(str,np.flatnonzero(keep)))
    x = z[keep,:]
    n = np.isnan(x).sum()
    for v in x.T:
        mask = np.isnan(v)
        sd = np.nanstd(v,ddof=1)
        v[mask] = (np.nanmean(v)-2.4*sd) + 0.3*sd*np.fromiter((next(gaussian) for _ in range(mask.sum())),float)
    d = execute(options,root/'dia','perseus','dia',table,design,'--first','TMX','--second','CTR','--seed','7')
    assert len(read(d/'imputed.tsv')) == n
    result = read(d/'matrix.tsv')
    assert [r['protein_id'] for r in result] == ids
    error = near([[r[j] for j in names] for r in result],x)
    comp = compare(d,x[:,[3,4,5,0,1,2]],ids,[3,3],0.1,orders)
    return dict(input_rows=len(z),samples=len(names),missing_planned_run='33',imputations=int(n),
                retained=len(x),max_matrix_error=error,contrast='TMX - CTR',tests=comp)


def tmt(options,root,orders,anova_orders):
    fetch(TMT+'TMT-composition.rtf','9d8d43c506bb66d0941307e2a13128893b0845918dea2302bcb23a42ac67df20')
    data = fetch(TMT+'MQ_txt.zip','2c9b68dcba7a69c493a56b6192b3b15e97adb34a07a67f2899cb638b46d8af18',True)
    raw = list(csv.DictReader(io.StringIO(data.decode()),delimiter='\t',quoting=csv.QUOTE_NONE))
    assert len({r['Protein IDs'] for r in raw})==len(raw)==9280
    flags=['Reverse','Potential contaminant','Only identified by site']
    cols=['Reporter intensity corrected '+str(i) for i in range(1,11)]
    fields=[*flags,'Unique peptides',*cols]
    def eligible(row):
        return not any(row[f] for f in flags) and int(row['Unique peptides'])>=1
    accept = [i for i,r in enumerate(raw) if eligible(r)]
    complete = [i for i in accept if all(float(raw[i][c])>0 for c in cols)]
    ids = [str(i) for i in complete]
    assert len(accept)==8815 and len(ids)==8558
    # A stricter complete-panel check for the figure. This is not an inferred paper rule.
    matrix=write(root/'tmt.tsv',['Protein IDs',*fields],([str(i),*(r[k] for k in fields)] for i,r in enumerate(raw)))
    design=write(root/'panel.tsv',['sample','group'],((k,'panel') for k in cols))
    prepared=execute(options,root/'panel','protein-groups','tmt',matrix,design)/'matrix.tsv'
    assert [r['protein_id'] for r in read(prepared)]==ids
    channels=[3,5,7,2,4,6,8,9,10]
    layout=write(root/'comparison.tsv',['sample','group'],zip([cols[i-1] for i in channels],
                 ['group33']*3+['control']*3+['group10']*3))
    x=np.log2(np.array([[float(raw[i][cols[j-1]]) for j in channels] for i in complete]))
    centered=x-np.median(x,axis=0)
    d=execute(options,root/'ttest','perseus','ttest',prepared,layout,'--seed','7','--first','group33',
              '--second','control','--transform','log2-median')
    test=compare(d,centered[:,:6],ids,[3,3],0,orders)
    f=execute(options,root/'anova','perseus','anova',prepared,layout,'--seed','0','--transform','log2-median')
    anova=compare(f,centered,ids,[3,3,3],0,anova_orders)
    book=openpyxl.load_workbook(io.BytesIO(fetch(FIGURE,'e7afeb97a60d0f052a597a9837d357d22ec248bfe7993dce72c5a31bec82560e')),
                                read_only=True,data_only=True)
    sheet=list(book['Figure 3r proteomics volc'].values)
    book.close()
    assert sheet[0][:3]==('Name','logp1','logFC1') and sheet[-1][:3]==(None,None,None)
    plotted=sheet[1:-1]
    assert len(plotted)==8558
    named=[raw[i]['Gene names'] for i in complete]
    ca=collections.Counter(named)
    cb=collections.Counter(row[0] for row in plotted)
    unique={row[0]:row for row in plotted if row[0] and cb[row[0]]==1}
    matches=[(i,unique[k]) for i,k in enumerate(named) if ca[k]==1 and k in unique]
    results=read(d/'results.tsv')
    delta=np.array([float(r['difference']) for r in results])
    near(delta,centered[:,:3].mean(axis=1)-centered[:,3:6].mean(axis=1))
    indices=[i for i,r in matches]
    fc=np.array([float(r[2]) for i,r in matches])
    logp=np.array([float(r[1]) for i,r in matches])
    residual=fc-delta[indices]
    original=x[:,:3].mean(axis=1)-x[:,3:6].mean(axis=1)
    logerr=np.abs(logp+np.log10([float(results[i]['p']) for i in indices]))
    assert len(matches)==8223 and np.max(abs(residual))<2.4e-6 and np.max(logerr)<0.0051
    return dict(original=len(raw),flag_and_peptide_filter=len(accept),full_panel=len(ids),ttest=test,anova=anova,
                unique_matches=len(matches),omitted=len(plotted)-len(matches),
                max_difference_error=float(np.max(abs(residual))),max_logp_error=float(np.max(logerr)),
                within_half_unit_last_decimal=int((logerr<=0.005).sum()),
                median_unadjusted_residual=float(np.median(fc-original[indices])))


def main():
    global source
    parser=argparse.ArgumentParser()
    for name in ('source','java','jar','rscript','out'):
        parser.add_argument('--'+name,required=True,type=lambda s:Path(s).resolve())
    opts=parser.parse_args()
    source=opts.source
    if not __debug__:
        raise RuntimeError("Run this verifier without Python -O")
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        path=root/'draws.txt'
        subprocess.run([shutil.which('pwsh') or 'powershell','-NoProfile','-File',HERE/'draws.ps1',path],check=True,timeout=90)
        stream=path.read_text().splitlines()
        assert len(stream)==100500 and stream[100000]=='1,0,3,2,4,5'
        orders=[[int(j) for j in row.split(',')] for row in stream[100000:]]
        result=dict(jar_sha256=digest(opts.jar.read_bytes()),numpy=np.__version__,scipy=scipy.__version__,
                    openpyxl=openpyxl.__version__,draws_sha256=digest(path.read_bytes()))
        result['p230']=ibaq(opts,root)
        print(result['p230'],flush=True)
        result['p020']=dia(opts,root,map(float,stream[:100000]),orders[:250])
        print(result['p020'],flush=True)
        result['p144']=tmt(opts,root,orders[:250],orders[250:])
        print(result['p144'],flush=True)
        for r in [result['p020']['tests'],result['p144']['ttest'],result['p144']['anova']]:
            assert r['different_calls']==0 and r['max_q_error']<1e-7,r
    with opts.out.open('x',encoding='utf8') as dest:
        json.dump(result,dest,indent=2,allow_nan=False)
        dest.write('\n')


if __name__=='__main__':
    main()
