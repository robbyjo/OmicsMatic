"""Compile the documented example against the actual JAR and compare a whole source case."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[3]


def pin(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def check(jar,jdk,out):
    assert not out.exists();out.mkdir();(out/'classes').mkdir()
    compile_args=[str(jdk/'bin/javac.exe'),'--release','17','-cp',str(jar),'-d',str(out/'classes'),str(ROOT/'examples/GctbPosteriorSamplesExample.java')]
    compiled=subprocess.run(compile_args,capture_output=True,text=True,encoding='utf8',timeout=60)
    assert compiled.returncode==0,compiled.stderr
    with zipfile.ZipFile(ROOT/'src/test/resources/org/jlinalg/gwas/gctb205-posterior/cases.zip')as z:
        fields=next(line.split('\t')for line in z.read('EXPECTED.tsv').decode().splitlines()if line.startswith('case-12\t'))
        (out/'case.bin').write_bytes(z.read(fields[0]+'.bin'))
    import os
    argv=[str(jdk/'bin/java.exe'),'-cp',str(jar)+os.pathsep+str(out/'classes'),'GctbPosteriorSamplesExample',str(out/'case.bin')]+fields[1:4]
    process=subprocess.run(argv,capture_output=True,text=True,encoding='utf8',timeout=60)
    (out/'example.stdout').write_text(process.stdout,encoding='utf8');(out/'example.stderr').write_text(process.stderr,encoding='utf8')
    assert process.returncode==0,process.stderr
    lines=process.stdout.splitlines();assert len(lines)==int(fields[4])+1
    for i,line in enumerate(lines[1:]):
        parts=line.split('\t');assert len(parts)==6 and int(parts[0])==i+1
        for actual,position in zip(parts[1:],[5,6,7,9,8]):
            expected=int(fields[position].split(',')[i],16)
            observed=struct.unpack('<I',struct.pack('<f',float(actual)))[0]
            assert observed==expected,(i,position,actual,expected)
    with jar.open('rb')as stream:jarpin=dict(bytes=jar.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())
    result=dict(status='PASS_ACTUAL_PRODUCING_JAR_DOCUMENTED_NATIVE_SAMPLE_EXAMPLE',producing_jar=jarpin,
        compiler_argv=compile_args,argv=argv,exit=process.returncode,complete_columns=int(fields[4]),statistics_compared=5*int(fields[4]),
        stdout=process.stdout,stderr=process.stderr,example_source=pin((ROOT/'examples/GctbPosteriorSamplesExample.java').read_bytes()),
        upstream_model_executed=False,source_case=fields[0],whole_goal_complete=False)
    (out/'CONTRACT.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8',newline='\n')
    print(json.dumps({k:result[k]for k in ['status','complete_columns','statistics_compared','producing_jar']}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['jar','jdk','out']:parser.add_argument('--'+name,type=Path,required=True)
    a=parser.parse_args();check(a.jar.resolve(),a.jdk.resolve(),a.out.resolve())
