"""Exercise full native verification after deliberate test-only manifest resealing.

Use a disposable complete copied software-control bundle, never original study
results. The original bundle is not modified. All test changes are restored.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


def pin(path):
    with path.open('rb')as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def check(java,jar,source,out):
    assert source.is_dir()and not out.exists()and not out.is_relative_to(source)
    out.mkdir();clone=out/'disposable-copy';shutil.copytree(source,clone)
    marker=clone/'COMPLETED.json';original_marker=marker.read_bytes();cases=[]
    def run(name,relative,mutate,input_file=False):
        target=clone/relative;before=target.read_bytes();manifest=clone/'CAPTURED-INPUTS.json';manifest_before=manifest.read_bytes()
        try:
            target.write_bytes(mutate(before));saved=json.loads(original_marker);saved['files'][relative]=pin(target)
            if input_file:
                entries=json.loads(manifest_before);entries[relative]['pin']=pin(target);manifest.write_text(json.dumps(entries,separators=(',',':'))+'\n',encoding='utf8');saved['files']['CAPTURED-INPUTS.json']=pin(manifest)
            marker.write_text(json.dumps(saved,separators=(',',':'))+'\n',encoding='utf8')
            argv=[str(java),'-Xmx2g','-cp',str(jar),'org.jlinalg.cli.GctbToolsCli','--verify',str(clone)]
            result=subprocess.run(argv,capture_output=True,text=True,encoding='utf8',timeout=180)
            assert result.returncode==2 and'FAIL2 NO RESULT ADMITTED:'in result.stderr,(name,result.returncode,result.stderr)
            error=result.stderr.splitlines()[0];assert'capture differs'not in error and'input changed'not in error,'Native audit must reject beyond test-resealed outer hashes'
            cases.append(dict(case=name,exit=2,original_reexecuted=False,test_only_manifests_resealed=True,error=error))
            print('NATIVE_CORRUPTION_PASS',name,flush=True)
        finally:
            target.write_bytes(before);manifest.write_bytes(manifest_before);marker.write_bytes(original_marker)
    def snp_change(data,column,value):
        lines=data.decode().splitlines();fields=lines[-1].split();fields[column]=value;lines[-1]=' '.join(fields);return ('\n'.join(lines)+'\n').encode()
    run('last-SNP-identifier','source/worker/result.snpRes',lambda b:snp_change(b,1,'unrecognized-final-SNP'))
    run('last-SNP-PIP','source/worker/result.snpRes',lambda b:snp_change(b,9,'0.12345678'))
    run('last-core-iteration-removed','source/worker/result.mcmcsamples/CoreParameters.mcmcsamples.txt',lambda b:b[:b.rstrip(b'\n').rfind(b'\n')+1])
    run('whole-sparse-tail-record-removed','source/worker/result.mcmcsamples/SnpEffects.mcmcsamples.bin',lambda b:b[:-12])
    run('last-eigen-value-NaN','inputs/ld/block1588.eigen.bin',lambda b:b[:-4]+bytes.fromhex('0000c07f'),True)
    run('source-exit0-scientific-error','source/worker/stdout.log',lambda b:b+b'\nError: injected software-control error despite exit0\n')
    assert marker.read_bytes()==original_marker
    for name,wanted in json.loads(original_marker)['files'].items():assert pin(source/name)==wanted and pin(clone/name)==wanted,name
    result=dict(status='PASS_COMPLETE_NATIVE_CORRUPTION_REFUSALS_AFTER_TEST_ONLY_RESEALING',producer=pin(jar),cases=cases,original_bundle_unchanged=True,test_copy_fully_restored=True,new_family_credit=0,whole_goal_complete=False)
    (out/'CORRUPTION-REFUSALS.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8');return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['java','jar','source','out']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();check(a.java.resolve(strict=True),a.jar.resolve(strict=True),a.source.resolve(strict=True),a.out.resolve())
