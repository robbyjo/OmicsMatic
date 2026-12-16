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
    for flag in ('java','jar','rscript','work','receipt',*extra):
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


import tarfile
import urllib.parse
import urllib.request

tool = 'tcgabiolinks'
args, root = setup('source')
expected_hash = "23f01de433ec0a1c3020ad513c75a631a037d0c85ef5423b57d883c8744336f0"
assert sha(args.source) == expected_hash
with tarfile.open(args.source) as archive:
    (root/'download.R').write_bytes(archive.extractfile('TCGAbiolinks/R/download.R').read())

# Independent metadata request with the same workflow.
terms = {'files.data_type':'Gene Expression Quantification','files.experimental_strategy':'RNA-Seq',
         'files.analysis.workflow_type':'STAR - Counts','files.data_category':'Transcriptome Profiling',
         'files.access':'open','cases.project.project_id':'TCGA-COAD'}
filters = {'op':'and','content':[{'op':'in','content':{'field':k,'value':[v]}} for k,v in terms.items()]}
fields = ['file_id','file_name','md5sum','file_size','state']
params = urllib.parse.urlencode(dict(filters=json.dumps(filters),fields=','.join(fields),size=5000))
with urllib.request.urlopen('https://api.gdc.cancer.gov/files?'+params,timeout=120) as response:
    data = json.load(response)['data']
rows = sorted(data['hits'],key=lambda x:x['file_id'])
assert 0 < len(rows) == data['pagination']['total']
with (root/'hits.tsv').open('x',encoding='utf8',newline='') as f:
    writer = csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
ref = Path(__file__).with_name('reference.R')
subprocess.run([args.rscript,'--vanilla',ref,'download.R','hits.tsv','expected.tsv'],cwd=root,timeout=120,check=True)
live = command('live','manifest')
m = live/'manifest.tsv'
assert read(m) == read(root/'expected.tsv')
replay = command('replay','manifest','--response',live/'gdc-files.json')
assert sha(m) == sha(replay/'manifest.tsv')
one = rows[0]
dest = command('selected','download','--manifest',m,'--id',one['file_id'])
ledger = read(dest/'downloads.tsv')
assert len(ledger)==1
local = dest/'files'/one['file_id']/one['file_name']
assert local.is_file() and local.stat().st_size==one['file_size']
assert hashlib.md5(local.read_bytes()).hexdigest()==one['md5sum']
assert sha(local)==ledger[0]['sha256']
assert b'unstranded' in local.read_bytes()[:1000]
command('missing','manifest','--response',root/'missing.json',code=3)
bad = json.loads((live/'gdc-files.json').read_text(encoding='utf8'))
bad['data']['pagination']['total'] += 1
(root/'incomplete.json').write_text(json.dumps(bad),encoding='utf8')
command('truncated','manifest','--response',root/'incomplete.json',code=2)
samples = read(live/'samples.tsv')
types = sorted({x['sample_type'] for x in samples})
finish(source_sha256=expected_hash,reference_sha256=sha(ref),files=len(rows),manifest_sha256=sha(m),
       manifest_match=True,replay=True,sample_types={k:sum(x['sample_type']==k for x in samples) for k in types},
       checked_file=one['file_id'],bytes=one['file_size'],md5=one['md5sum'],sha256=sha(local),
       scope='Open STAR expression manifest and a single public file. Original sample list unavailable.')
