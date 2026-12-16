# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the CLI to the upstream pooled alignments and Scanpy reference."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def read(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def main():
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    args = argparse.ArgumentParser()
    for key in ['java','jar','python','fixture','work','receipt']:
        args.add_argument('--'+key,type=Path,required=True)
    args.add_argument('--pilot',type=Path,help='Optional local test-class directory')
    p = args.parse_args()
    fixture, out = p.fixture.resolve(), p.work.resolve()
    out.mkdir(parents=True,exist_ok=False)
    java = [p.java.resolve(),'-jar',p.jar.resolve()]
    if p.pilot:
        import os
        java = [p.java.resolve(),'-cp',os.pathsep.join(map(str,(p.pilot.resolve(),p.jar.resolve()))),
                'org.jlinalg.cli.Pilot']

    def run(command, subdir, code=0):
        target = out/subdir
        proc = subprocess.run([*java,*command,'--out',target,*([] if p.pilot else ['--no-config','--no-log'])],
                              capture_output=True,cwd=out,timeout=600)
        if proc.returncode != code:
            raise RuntimeError((proc.returncode,proc.stderr[-850:]))
        assert json.loads((target/'analysis-status.json').read_bytes())['exit_code']==code
        if code:
            message = 'SKIP3' if code==3 else 'FAIL2'
            assert message in (target/'WARNINGS.md').read_text(encoding='utf8')
            assert message.encode() in proc.stderr
            assert not any((target/n).exists() for n in ('aggregate.tsv','alignments.tsv','trends.tsv'))
        return target

    bins = run(['optbinning','pseudotime','--reference',fixture/'reference-time.tsv',
                '--query',fixture/'query-time.tsv','--points','14'],'bins')
    command = ['genes2genes','align','--genes',fixture/'genes.tsv','--grid',bins/'grid.tsv',
               '--cells',bins/'cells.tsv','--reference',fixture/'reference.tsv','--query',fixture/'query.tsv']
    run(command+['--python',out/'absent'],'unavailable',3)
    malformed = list(command)
    malformed[malformed.index('--grid')+1]=bins/'splits.tsv'
    run(malformed+['--python',p.python.absolute()],'malformed',2)
    expected = {r['Gene']:r for r in read(fixture/'expected.tsv')}
    assert len(expected)==5
    result = {'jar_sha256':digest(p.jar),'reference_sha256':digest(Path(__file__).with_name('reference.py')),
              'verifier_sha256':digest(Path(__file__)), 'fixture_sha256':{f.name:digest(f) for f in
              sorted(fixture.iterdir()) if f.suffix in ('.txt','.tsv')},'pilot':bool(p.pilot),
              'unavailable':3,'malformed':2}
    order = [r['gene'] for r in read(fixture/'genes.tsv')]
    for scale in ['counts','log']:
        cmd = list(command)
        if scale=='log':
            for k in ['--reference','--query']:
                cmd[cmd.index(k)+1] = fixture/(k[2:]+'-log.tsv')
        dest = run(cmd+['--scale',scale,'--python',p.python.absolute()],scale)
        rows = read(dest/'alignments.tsv')
        assert [r['gene'] for r in rows] == order
        assert read(dest/'aggregate.tsv')[0]['alignment']==(fixture/'expected.txt').read_text(encoding='ascii')
        maxerr = {}
        def check(a,b,key):
            err = abs(float(a)-float(b))
            assert math.isfinite(err) and err < 1e-8, (scale,key,err,a,b)
            maxerr[key] = max(maxerr.get(key,0),err)
        for r in rows:
            ref = expected[r['gene']]
            assert ref['alignment']==r['alignment'],(scale,r,ref)
            for k,j in [('similarity','alignment_similarity_percentage'),('cost','opt_alignment_cost'),('l2fc','l2fc')]:
                check(r[k],ref[j],k)
            flag = float(ref['alignment_similarity_percentage'])<=.5 and float(ref['opt_alignment_cost'])>=30
            assert r['r046_selected']==str(flag).lower()
        trends = read(dest/'trends.tsv')
        actual = read(fixture/'expected-trends.tsv')
        assert len(trends)==len(actual)==140
        for a,b in zip(trends,actual):
            for k in ('gene','trajectory','point'):
                assert a[k]==b[k]
            for k in ('pseudotime','density','mean','sd'):
                check(a[k],b[k],k)
        result[scale] = dict(exact_gene_paths=len(rows),exact_aggregate=True,
                             trend_rows=len(trends),maximum_absolute_error=maxerr)
        result['versions'] = {r['package']:r['version'] for r in read(dest/'versions.tsv')}
    text = json.dumps(result,indent=2)+'\n'
    p.receipt.write_text(text,encoding='utf8')
    print(text)

if __name__=='__main__':
    main()
