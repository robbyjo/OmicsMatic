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


import math
import tarfile
import openpyxl
from pypdf import PdfReader

tool = 'lipid-heatmap'
args, root = setup('rscript','workbook','archive')
assert sha(args.workbook) == 'c33fae880d0ccdf7fea20154cf8168b3e3b0d029e8d39dec621260198736e862'
assert sha(args.archive) == 'd776d3ee9e284085f6ec1b7717afcd5c4addad60d2f1f4f220cda788c8ac4643'
original = root / 'original.R'
with tarfile.open(args.archive) as archive:
    original.write_bytes(archive.extractfile('gplots/R/heatmap.2.R').read())
assert sha(original) == 'dffebd65a1fe15a1d2733c590daa8d10d9c90001c23f3b7996bd16b180a71a4f'

# Do not fill gaps in the significant-association workbook.
traits = ['ApoB','XS-VLDL-P','IDL-P','S-LDL-P']
models = {}
book = openpyxl.load_workbook(args.workbook,read_only=True,data_only=True)
sheet = book['TableS5_all_lead_SNP_assoc']
for row in sheet.iter_rows(min_row=3,max_col=12,values_only=True):
    trait, key = row[4], (row[6],row[8],row[9])
    if trait in traits:
        model = models.setdefault(key,{})
        assert trait not in model
        model[trait] = float(row[11])
book.close()
complete = {k:v for k,v in models.items() if set(v)==set(traits)}
assert len(complete)>=2 and {v['ApoB']>0 for v in complete.values()} == {False,True}
data = root/'betas.tsv'
with data.open('w',newline='') as f:
    w = csv.writer(f,delimiter='\t')
    w.writerow(['SNP',*traits])
    for key,v in complete.items():
        w.writerow([key[0],*(v[t] for t in traits)])
result = command('paper','cluster','--input',data,'--rscript',args.rscript)
ref = Path(__file__).with_name('reference.R')
subprocess.run([args.rscript,'--vanilla',ref,original],check=True,cwd=root,timeout=120)
expected = list(csv.reader((root/'reference.tsv').open(),delimiter='\t'))
matrix = read(result/'scaled.tsv')
assert len(matrix)==len(complete)==len(expected)-1
for values,row in zip(expected[1:],matrix,strict=True):
    assert values[0]==row['SNP']
    for trait,v in zip(traits,values[1:],strict=True):
        assert math.isclose(float(row[trait]),float(v),abs_tol=1e-13)
assert [row['SNP'] for row in read(result/'row-order.tsv')]==(root/'reference-order.txt').read_text().splitlines()
marks = [(k[0],t) for k,v in complete.items() for t in traits if abs(v[t])==max(map(abs,v.values()))]
assert [(r['SNP'],r['trait']) for r in read(result/'maxima.tsv')]==marks
fig = PdfReader(result/'heatmap.pdf')
assert len(fig.pages)==1 and all(t in fig.pages[0].extract_text().replace("\u2212","-").splitlines() for t in traits)
bad = root/'bad.tsv'
bad.write_text('SNP\tApoB\tIDL-P\nA\t1\t-1\nB\t0\t1\n')
command('zero','cluster','--input',bad,'--rscript',args.rscript,code=2)
command('skip','cluster','--input',data,'--rscript',root/'absent',code=3)
bad.write_text('SNP\tApoB\tIDL-P\nA\t1\t-1\nB\t-1\t0.3\n')
tie = command('tie','cluster','--input',bad,'--rscript',args.rscript)
assert len(read(tie/'maxima.tsv'))==3
finish(reference_sha256=sha(ref),source_sha256=sha(original),workbook_sha256=sha(args.workbook),
       subjects='Table S5 complete variant and allele combinations',snps=len(matrix),traits=traits,
       row_order_matches=True,absolute_tolerance=1e-13,versions=(result/'versions.txt').read_text().splitlines())
