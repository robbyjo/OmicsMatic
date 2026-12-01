"""Capture complete original CLI tables and public marker-API values; never import Java."""
import argparse
import base64
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[3]
ARCHIVE_SHA = 'f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a'
PROBE = 'tools/literature/gwama/original_marker_probe.cpp'
FIELDS = ['studies','beta','standardError','lower95Beta','upper95Beta','z','pValue','negativeLog10P',
          'q','qPValue','iSquared','oddsRatio','oddsRatioStandardError','lower95OddsRatio','upper95OddsRatio']


def pin(path):
    with path.open('rb') as f:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(f,'sha256').hexdigest())


def encoded(raw):
    return base64.b64encode(raw).decode('ascii')


def rows(binary, large=False, single=False):
    n = 1 if single else 8 if large else 3
    count = 1025 if large else 9
    rng = random.Random(702731)
    result=[]
    for j in range(count):
        members=[]
        for i in range(n):
            if large and j % 13 == 0 and i > j % n:
                continue
            b = rng.uniform(-0.8,0.9) + (j % 7 - 3) * 0.3
            s = rng.uniform(0.07,0.7)
            if j == 0: b = 0
            if j == 1: b = 0.125; s = 0.25
            if j == 2: b = (-1 if i % 2 else 1) * 3; s = 0.1
            if j == 3: b = 40; s = 1
            if j == 4: b = 1e-10 * (i+1); s = 0.1
            if j == 5: b = 1000; s = 1
            if binary:
                # Keep representable OR inputs; quantitative controls cover OR-display overflow.
                b = min(b,40)
                a, second = math.exp(b), math.exp(b - 1.96*s)
            else:
                a, second = b, s
            members.append(dict(cohort=i, first=format(a,'.17g'), second=format(second,'.17g')))
        result.append(dict(id='variant_'+format(j,'05d'), inputs=members))
    return result, n


def run(args):
    work=args.out.resolve();work.mkdir()
    source=args.source.resolve();compiler=args.compiler.resolve();runtime=args.runtime.resolve();zlib=args.zlib.resolve()
    build=json.loads(args.build.read_bytes())
    assert build['source_archive']['sha256']==ARCHIVE_SHA and not build['original_source_patched']
    assert pin(runtime)==build['binary']
    assert {p.name for p in source.iterdir()}==set(build['complete_source_files'])
    assert all(pin(source/n)==p for n,p in build['complete_source_files'].items())
    assert pin(compiler)==build['compiler_executable']
    env=dict(os.environ,PATH=str(compiler.parent)+os.pathsep+os.environ['PATH'])
    probe=work/('original-marker-probe.exe' if os.name=='nt' else 'original-marker-probe')
    original=[source/(n+'.cpp') for n in ['marker','statistics','study','chisquaredistr','normaldistr','gammaf','igammaf','ap','global','problem','tools','cohort','commandLine','readFile']]
    command=[str(compiler),str(ROOT/PROBE),*[str(p) for p in original],'-I'+str(source),'-I'+str(zlib),str(zlib/'libz.a'),'-O3','-march=x86-64','-static']
    if os.name=='nt':command+=['-Wl,--no-insert-timestamp']
    command+=['-o',str(probe)]
    compiled=subprocess.run(command,cwd=work,env=env,capture_output=True,timeout=300)
    (work/'compile.stdout.log').write_bytes(compiled.stdout);(work/'compile.stderr.log').write_bytes(compiled.stderr)
    assert compiled.returncode==0,'Probe link failed; inspect its own diagnostics'
    cases=[]
    specs=[('fixed-quantitative',False,False,False,False,1),('random-quantitative',False,True,False,False,1),
           ('fixed-binary',True,False,False,False,1),('random-binary',True,True,False,False,1),
           ('single-study',False,False,False,True,1),('single-study-random',False,True,False,True,1),
           ('complete-1025-variants-fixed',False,False,True,False,1),('complete-1025-variants-random',False,True,True,False,1),
           ('explicit-output-lambda-fixed',False,False,False,False,2.3),('explicit-output-lambda-random',False,True,False,False,2.3)]
    for name,binary,re,large,single,lam in specs:
        cwd=work/name;cwd.mkdir()
        variants,n=rows(binary,large,single)
        files=[]
        for i in range(n):
            header='MARKERNAME EA NEA '+('OR OR_95L' if binary else 'BETA SE')+' N EAF\n'
            lines=[v['id']+' A G '+x['first']+' '+x['second']+' 100 0.25\n' for v in variants for x in v['inputs'] if x['cohort']==i]
            raw=(header+''.join(lines)).encode('ascii');filename='cohort-'+str(i)+'.txt';(cwd/filename).write_bytes(raw)
            files.append(dict(name=filename,bytes_base64=encoded(raw)))
        (cwd/'filelist.txt').write_text(''.join(f['name']+'\n' for f in files),encoding='ascii',newline='\n')
        cmd=[str(runtime),'-i','filelist.txt','-o','original']
        if not binary:cmd+=['-qt']
        if re:cmd+=['-r']
        result=subprocess.run(cmd,cwd=cwd,capture_output=True,timeout=60)
        (cwd/'stdout.log').write_bytes(result.stdout);(cwd/'stderr.log').write_bytes(result.stderr)
        assert result.returncode==0 and (cwd/'original.err.out').read_bytes()==b''
        raw=(cwd/'original.out').read_bytes();table=[line.split('\t') for line in raw.decode().splitlines()]
        assert len(table)==len(variants)+1 and {v['id'] for v in variants}=={r[0] for r in table[1:]}
        assert all(len(r)==len(table[0]) for r in table)
        text=''
        for v in variants:
            text+=f"{v['id']} {int(binary)} {int(re)} {lam} {len(v['inputs'])}\n"
            text+=''.join(x['first']+' '+x['second']+'\n' for x in v['inputs'])
        (cwd/'probe-input.txt').write_text(text,encoding='ascii',newline='\n')
        reference=subprocess.run([str(probe)],input=text.encode(),cwd=cwd,capture_output=True,timeout=60)
        (cwd/'probe.stdout.tsv').write_bytes(reference.stdout);(cwd/'probe.stderr.log').write_bytes(reference.stderr)
        assert reference.returncode==0 and reference.stderr==b'' and (cwd/'probe.err.log').read_bytes()==b''
        values=[line.split('\t') for line in reference.stdout.decode().splitlines()]
        assert len(values)==len(variants) and [r[0] for r in values]==[v['id'] for v in variants]
        assert all(len(r)==len(FIELDS)+1 for r in values)
        for v,r in zip(variants,values):v['original_marker_values']=dict(zip(FIELDS,r[1:]))
        cases.append(dict(case=name,binary=binary,random_effect=re,explicit_output_lambda=lam,complete_cohorts=n,
            complete_variants=len(variants),complete_input_rows=sum(len(v['inputs']) for v in variants),
            cohorts=files,variants=variants,original_cli_command=cmd[1:],original_cli_stdout_base64=encoded(result.stdout),
            original_cli_stderr_base64=encoded(result.stderr),original_cli_table_base64=encoded(raw),
            original_cli_output_lambda=1,original_marker_probe_stdout_base64=encoded(reference.stdout),
            probe_compares_complete_native_input_population=True,java_used_to_generate_reference=False,biological_dataset=False))
    assert all(pin(source/n)==p for n,p in build['complete_source_files'].items())
    report=dict(schema_version=1,status='COMPLETE_ORIGINAL_GWAMA222_CLI_AND_UNMODIFIED_MARKER_API_REFERENCES',
        source_archive=build['source_archive'],source_url=build['source_url'],complete_source_files=build['complete_source_files'],
        compiler_version=build['compiler_version'],original_binary=build['binary'],zlib_bootstrap=build['zlib_bootstrap'],
        literal_version_stdout=build['literal_version_stdout'],literal_analysis_log_label=build['literal_analysis_log_label'],
        probe_source=pin(ROOT/PROBE),probe_binary=pin(probe),probe_compile_command=command,cases=cases,
        original_source_patched=False,java_used_to_generate_references=False,author_recipe_reproduced=False,
        whole_gwama_workflow_qualified=False,new_family_credit=0,whole_goal_complete=False)
    raw=json.dumps(report,indent=2,allow_nan=False).encode()+b'\n'
    with args.reference.open('xb') as f:f.write(gzip.compress(raw,mtime=0))
    print(json.dumps(dict(status=report['status'],cases=len(cases),complete_variants=sum(c['complete_variants'] for c in cases),
        complete_input_rows=sum(c['complete_input_rows'] for c in cases),reference=pin(args.reference))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['source','compiler','runtime','build','zlib','out','reference']:p.add_argument('--'+name,type=Path,required=True)
    run(p.parse_args())
