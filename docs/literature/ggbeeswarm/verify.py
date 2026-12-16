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


import xml.etree.ElementTree as ET
import random
def fixture(p):
    rng=random.Random(10513)
    with p.open('x',newline='',encoding='utf8') as fp:
        w=csv.writer(fp,delimiter='\t',lineterminator='\n')
        w.writerow(['organ','anno_group','logFC'])
        for j,organ in enumerate(['ileum','colon','stomach','duodenum']):
            for k,label in enumerate(['F & G','A','T < B','X','Y']):
                if organ=='colon' and k%2==1:
                    continue
                count=[15,27,1,32,14][k]
                for i in range(count):
                    value=(i%4 if k==0 else 1.0 if k==4 else round(rng.gauss(.8*j-1,1.5),4))
                    w.writerow([organ,label,value])


tool = 'ggbeeswarm'
args, root = setup()
fixture(root/'source.tsv')
reference = Path(__file__).with_name('reference.R')
subprocess.run([args.rscript,'--vanilla',reference,'source.tsv','positions.tsv','median.tsv','versions.txt'],
               cwd=root,timeout=150,check=True)
d = command('distribution','age-organ','--input',root/'source.tsv')
points = read(d/'points.tsv')
medians = read(d/'medians.tsv')
expected = read(root/'positions.tsv')
expected_medians = read(root/'median.tsv')


def key(r):
    return (r['organ'],r['anno_group'],float(r.get('value',r.get('logFC',r.get('median')))),
            float(r.get('position',r.get('level'))))


def compare(actual, ref):
    error = 0.
    for a,b in zip(sorted(map(key,actual)),sorted(map(key,ref)),strict=True):
        assert a[:2]==b[:2] and abs(a[2]-b[2]) < 1e-14 and abs(a[3]-b[3]) < 1e-10, (a,b)
        error = max(error,abs(a[3]-b[3]))
    return error


assert len(points) == 297 and len(medians) == 18
assert compare(medians, expected_medians) == 0
err = compare(points, expected)
assert len(ET.parse(d/'age-organ.svg').findall('.//{http://www.w3.org/2000/svg}circle')) == len(points)+len(medians)
command('absent','age-organ','--input',root/'absent.tsv',code=3)
(root/'bad.tsv').write_text('organ\tanno_group\tlogFC\ncolon\tNA\t4\n',encoding='utf8')
command('bad','age-organ','--input',root/'bad.tsv',code=2)
finish(synthetic=True, reference_sha256=sha(reference), versions=(root/'versions.txt').read_text(),
       positions=len(points), medians=len(medians), max_position_error=err, svg_sha256=sha(d/'age-organ.svg'))
