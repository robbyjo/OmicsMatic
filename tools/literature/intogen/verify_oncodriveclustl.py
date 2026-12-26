# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both native exports with 1.1.3 on generated inputs. Never downloads data."""
import os, shutil, sys, tarfile
from pathlib import Path
import json, hashlib, itertools, csv, io, subprocess, argparse, tempfile, math

def prepare(directory):
    directory.mkdir(parents=True, exist_ok=True)
    seq = 'A'*180 + 'TATCGGACAGTTGGCCGTAAGG'*80
    (directory/'chr1.txt').write_bytes(seq.encode())
    (directory/'ref.fa').write_bytes(('>chr1\n'+seq+'\n').encode())
    sig = {a+b+c+'>'+x: i%31+1 for i,(a,b,c,x) in enumerate(itertools.product('ACGT',repeat=4)) if b!=x}
    (directory/'signature.json').write_bytes(json.dumps(sig,sort_keys=True).encode())
    m = 'CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n'
    r = 'CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\tSTRAND\n'
    for n,(name,exons,positions) in enumerate([
        ('SAME',[(40,120)], [80]*4),
        ('SPREAD',[(210,390)], [211,215,219,287,301,299,294,350,376,377]),
        ('JOIN',[(420,475),(514,557)], [471,474,514,515,515,554]),
        ('BELOW',[(580,620)], [600]),
        ('EMPTY',[(630,680)], []),
        ('APART',[(710,810)], [718,804]),
        ('SHORT',[(844,859)], [845,846,858]),
        ('EDGES',[(902,933),(960,1040)], [902,903,933,962,969,1039,1040,1040]),
        ('DENSE',[(1120,1340)], [1121+(7*i+i*i)%215 for i in range(102)]),
    ],1):
        for a,b in reversed(exons):
            strand = '-' if name=='JOIN' else '+'
            r += f'1\t{a}\t{b}\tG{n}\t{name}\t{strand}\n'
        for i,x in enumerate(positions):
            ref=seq[x-1]
            alt='G' if ref=='C' else 'C'
            sample=i if name=='SAME' else i//2
            m += f'1\t{x}\t{ref}\t{alt}\ts{sample}\n'
    (directory/'regions.tsv').write_bytes(r.encode())
    (directory/'cohort.tsv').write_bytes(m.encode())

def original(directory, seed):
    import bgreference
    from oncodriveclustl.main import main
    bgreference.REF_PATHS['hg38']=str(directory)
    bgreference.REF_MMAPS['hg38']={}
    output=directory/f'original-{seed}'
    main(['-i',str(directory/'cohort.tsv'),'-r',str(directory/'regions.tsv'),
          '-g','hg38','-sim','region_restricted','-n','1000','-kmer','3',
          '-sig',str(directory/'signature.json'),'--concatenate','-c','1',
          '-o',str(output),'--seed',str(seed)], standalone_mode=False)
    return {name:(output/name).read_text() for name in TABLES}

TABLES=('elements_results.txt','clusters_results.tsv')
SEEDS=(17,4294967294)

def compare(expected, actual):
    errors = {}
    rows, cells = {}, 0
    for file in TABLES:
        ref = list(csv.reader(io.StringIO(expected[file]),delimiter='\t'))
        got = list(csv.reader(io.StringIO(actual[file]),delimiter='\t'))
        if not ref or len(ref)!=len(got) or ref[0]!=got[0]:
            raise ValueError(f'Unexpected table shape or columns in {file}')
        rows[file] = len(ref)-1
        for i,(a,b) in enumerate(zip(ref[1:],got[1:]),1):
            if len(a)!=len(b) or len(a)!=len(ref[0]):
                raise ValueError(f'Wrong number of fields in {file} row {i}')
            for key,x,y in zip(ref[0],a,b):
                cells+=1
                if key in ('SCORE','FRA_UNIQ_SAMPLES','P','P_ANALYTICAL','P_EMPIRICAL','P_TOPCLUSTER',
                           'Q_ANALYTICAL','Q_EMPIRICAL','Q_TOPCLUSTER') and x and y:
                    errors[key] = max(errors.get(key,0.),abs(float(x)-float(y)))
                    if math.isclose(float(x),float(y),rel_tol=2e-12,abs_tol=2e-15):
                        continue
                if x!=y:
                    raise ValueError(f'{file} row {i} {key}: expected {x!r}, got {y!r}')
    return dict(rows=rows, compared_cells=cells, max_abs_difference=errors)

SOURCE_SHA='97f0a1e413f2f9924239bb00bf861f408eed502fd39e472a4035d65643b6896d'

def sha(file):
    with Path(file).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def verify(root, java, jar, oracle):
    src=root/'inputs'
    report=dict(release='1.1.3', source_archive=SOURCE_SHA, jar=sha(jar), verifier=sha(__file__),
                inputs={f.name:sha(f) for f in src.iterdir() if f.is_file()}, exits={}, cases={})
    def run(key, seed, signature, expected):
        out=root/key
        process=subprocess.run([java,'-jar',str(jar),'intogen','clustl','--mutations',str(src/'cohort.tsv'),
            '--regions',str(src/'regions.tsv'),'--reference',str(src/'ref.fa'),'--signature',str(signature),
            '--seed',str(seed),'--out',str(out)],cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
            text=True,timeout=180)
        report['exits'][key]=process.returncode
        if process.returncode!=expected or json.loads((out/'analysis-status.json').read_text())['exit_code']!=expected:
            raise ValueError(key+' returned an unexpected exit code. '+process.stdout[-800:])
        warning=(out/'WARNINGS.md').read_text()
        if (out/'work').exists() or (out/'products').exists():
            raise ValueError(key+' left a staging directory')
        if expected:
            if ('SKIP3' if expected==3 else 'FAIL2') not in warning or any((out/n).exists() for n in (*TABLES,'eligibility.tsv')):
                raise ValueError(key+' did not clearly suppress results')
        else:
            actual={f:(out/f).read_text() for f in TABLES}
            report['cases'][key]=compare(oracle[str(seed)],actual)
            audit=list(csv.DictReader(io.StringIO((out/'eligibility.tsv').read_text()),delimiter='\t'))
            if len(audit)!=9 or sum(x['STATUS']=='tested' for x in audit)!=6 or 'blank P values' not in warning:
                raise ValueError('Unexpected eligibility audit or warnings')
    for seed in SEEDS:
        run('seed-'+str(seed),seed,src/'signature.json',0)
    run('missing',17,src/'absent.json',3)
    (root/'invalid.json').write_text('{"AAA>T":-1}')
    run('invalid',17,root/'invalid.json',2)
    report['status']='PASS'
    (root/'comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--java',default='java')
    parser.add_argument('--work',type=Path,required=True)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--recorded',type=Path,help='Use the generated original tables in ONCODRIVECLUSTL.json')
    mode.add_argument('--source-archive',type=Path,help='Rerun the reference with a local installation and its PyPI archive')
    a=parser.parse_args()
    if not a.jar.is_file() or not shutil.which(a.java) or not (a.source_archive or a.recorded).is_file():
        print('SKIP3. Supply Java, a built JAR and the indicated reference file.',file=sys.stderr)
        return 3
    root=a.work.resolve()
    root.mkdir(parents=True)
    directory=root/'inputs'
    prepare(directory)
    if a.recorded:
        record=json.loads(a.recorded.read_text(encoding='utf-8'))
        if record['runtime']['packages']['oncodriveclustl']['sha256']!=SOURCE_SHA:
            raise ValueError('Wrong recorded release')
        expected=record['controls']['release']['inputs']
        if expected!={f.name:sha(f) for f in directory.iterdir()}:
            raise ValueError('Generated inputs differ from the recorded run')
        oracle=record['original_output']
    else:
        if sys.platform!='linux':
            print('SKIP3. Use a Linux reference installation or --recorded for the offline check.',file=sys.stderr)
            return 3
        if sha(a.source_archive)!=SOURCE_SHA:
            raise ValueError('Supply the original PyPI 1.1.3 source archive')
        os.environ.update(BGCACHE_HOME=str(root),BBGLAB_HOME=str(root),MPLCONFIGDIR=str(root/'mpl'),
                          OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        import oncodriveclustl
        code=Path(oncodriveclustl.__file__).resolve().parent
        with tarfile.open(a.source_archive,mode='r:gz') as archive:
            prefix='oncodriveclustl-1.1.3/oncodriveclustl/'
            for entry in archive:
                if entry.isfile() and entry.name.startswith(prefix):
                    if sha(code/entry.name[len(prefix):])!=hashlib.sha256(archive.extractfile(entry).read()).hexdigest():
                        raise ValueError('Original distribution mismatch in '+entry.name)
        oracle={str(s):original(directory,s) for s in SEEDS}
    report=verify(root,a.java,a.jar.resolve(),oracle)
    print('PASS',report['cases'])
    return 0

if __name__=='__main__':
    try:
        sys.exit(main())
    except ImportError as e:
        print('SKIP3.',e,'Install the missing dependency where permitted or use --recorded.',file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print('FAIL2.',e,'Inspect the inputs and use a new work directory.',file=sys.stderr)
        sys.exit(2)
