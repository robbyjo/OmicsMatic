"""Run independent reference checks on a packaged JAR. Use a new work directory."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O to enable all checks.")


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def command(label, *arguments, code=0):
    result = root / label
    p = subprocess.run([args.java, '-jar', args.jar, tool, *arguments, '--out', result,
                        '--no-config', '--no-log'],cwd=root,timeout=600,capture_output=True,text=True)
    assert p.returncode == code, (label,p.returncode,p.stderr)
    assert json.loads((result/'analysis-status.json').read_text())['exit_code'] == code
    if code:
        assert ('SKIP3' if code == 3 else 'FAIL2') in p.stderr
        assert not list(result.glob('*.tsv'))
    return result


def setup(*extra):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('java','jar','work','receipt',*extra):
        parser.add_argument('--'+flag,type=lambda x: Path(x).resolve(),required=True)
    a = parser.parse_args()
    a.work.mkdir(parents=True)
    assert not a.receipt.exists()
    return a, a.work


def finish(**checks):
    report = dict(tool=tool,jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),exits=[0,2,3],**checks)
    with args.receipt.open("x",encoding="utf8") as f:
        print(json.dumps(report,indent=2),file=f)
    print(report)


import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import plotnine as p9
from adjustText import adjust_text
from pypdf import PdfReader

tool = 'gut-plots'
args, root = setup('rscript','notebooks')
os.chdir(root)


def cells(name, checksum):
    f = args.notebooks / (name+'.ipynb')
    assert sha(f)==checksum
    return [''.join(c['source']) for c in json.loads(f.read_bytes())['cells'] if c['cell_type']=='code']


def compare(result, reference):
    ref, fig = [PdfReader(p) for p in (reference,result/'plot.pdf')]
    assert len(ref.pages)==len(fig.pages)==1
    # Compare drawing instructions independently of the timestamp in the PDF envelope.
    expected = ref.pages[0].get_contents().get_data()
    actual = fig.pages[0].get_contents().get_data()
    assert len(expected)>500
    if result.name=='points':
        # R can round line and label coordinates to adjacent hundredths of a point.
        for a,b in zip(expected.splitlines(),actual.splitlines(),strict=True):
            if a!=b:
                left,right = a.split(),b.split()
                assert len(left)==len(right)
                if left[-1]==b'l':
                    assert left[-1]==right[-1] and len(left)==3
                    xy=slice(0,2)
                else:
                    assert left[9]==b'Tm' and left[-1]==b'Tj' and left[:7]==right[:7] and left[9:]==right[9:]
                    xy=slice(7,9)
                np.testing.assert_allclose(list(map(float,left[xy])),list(map(float,right[xy])),rtol=0,atol=.010001)
    else:
        assert expected==actual, (reference,len(expected),len(actual))
    return (result/'versions.txt').read_text().splitlines()


cell = cells('adjusttext','fa11baec3b2a35f60a417619d176767052a6a7b13c74b3b291ac264a80d5ce9b')[46]
cts_ordered = ['Alpha','Beta','At boundary','Far','No variance']
n_cats_per_cov = pd.DataFrame({'sampleID':[110,111,400,450,399]},index=cts_ordered)
mean_var_expl = pd.DataFrame({'overall':[.31,.311,.5,.4,0]},index=cts_ordered)
data = root/'variance.tsv'
n_cats_per_cov.join(mean_var_expl).to_csv(data,sep='\t',index_label='cell_type')
variance = command('variance','variance','--input',data,'--python',sys.executable)
np.random.seed(42)
FIGURES = {}
exec(compile(cell,'R046_variance','exec'))
fig.savefig('variance.pdf')
positions = read(variance/'positions.tsv')
assert [x['name'] for x in positions]==['Alpha','Beta']
np.testing.assert_allclose([[float(x['label_x']),float(x['label_y'])] for x in positions],
                           [t.get_position() for t in texts],atol=1e-10,rtol=0)
variance_versions = compare(variance,'variance.pdf')
plt.close('all')

code = cells('plotnine','7dddf838e6d1de5d371b5d341e5f6af884b414138c3f63865ecbdbc10165bd91')
pairs = root/'pairs.tsv'
pairs.write_text('source\ttarget\nAlpha\tBeta\n')
cell_types = np.union1d(['Alpha'],['Beta'])
d = pd.DataFrame(dict(gene=['G'+str(i) for i in range(16)],cell_type=['Alpha']*10+['Beta']*2+['Other']*4,
                      type=['All_celltypes']*10+['panel']*6,padj=[.05]*14+[.051,np.nan],
                      log2FoldChange=[.7]*12+[-.501,-.5,1.,1.]))
dea = root/'dea.tsv'
d.to_csv(dea,sep='\t',index=False,na_rep='NA')
bars = command('bars','deg','--input',dea,'--pairs',pairs,'--python',sys.executable)
assert '1 rows' in (bars/'WARNINGS.md').read_text()
all_dea = d.copy()
all_dea['contrast'] = all_dea.cell_type + np.where(all_dea.type=='All_celltypes',' (SI)',' (EXT)')
exec(code[2])
exec(code[6])
exec(code[7])
assert dict(zip(all_sig.contrast,all_sig['count']))=={'Alpha (SI)':10,'Beta (EXT)':2,'Other (EXT)':1}
for row,(_,expected) in zip(read(bars/'counts.tsv'),all_sig.iterrows(),strict=True):
    assert row['contrast']==expected.contrast and row['target_in_ccc'].lower()==str(expected.target_in_ccc).lower()
    assert int(row['count'])==expected['count'] and abs(float(row['log10_count'])-expected.log10_count)<1e-12
eval(code[8].strip()).save('counts.pdf',verbose=False)
bar_versions = compare(bars,'counts.pdf')

rp = cells('ggrepel','cfeae18685a882f776a4a71c421643fa8f9151c999d08908a1429f7c906838d3')[9]
corr = root/'correlations.tsv'
corr.write_text('gene\tx\tcorr\thighlight\nA\t1\t0.4\tno\nB\t2\t0.3\tyes\nC\t3\t-0.2\tyes\nD\t4\t-0.7\tno\n')
points = command('points','correlations','--input',corr,'--rscript',args.rscript)
(root/'figures').mkdir()
# Load just the notebook's needed dplyr verbs. Leave every plotting statement unchanged.
rp = rp.replace("ggplot(ll","set.seed(42)\nggplot(ll").replace('library(tidyverse)','library(dplyr)\nlibrary(ggplot2)').replace('library(ggfun)','')
(root/'correlation.R').write_text('ll <- read.delim("correlations.tsv")\n'+rp)
subprocess.run([args.rscript,'--vanilla','correlation.R'],check=True,timeout=120)
r_versions = compare(points,next((root/'figures').glob('*.pdf')))
command('skip','variance','--input',data,'--python',root/'absent',code=3)
command('fail','deg','--input',data,'--pairs',pairs,'--python',sys.executable,code=2)
finish(data='Synthetic boundary cases',notebook_code_cells=[46,8,9],compared_pdf_content_streams=3,r_line_tolerance_pt=.01,
       variance=variance_versions,deg=bar_versions,correlations=r_versions)
