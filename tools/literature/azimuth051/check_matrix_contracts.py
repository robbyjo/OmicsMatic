# SPDX-License-Identifier: GPL-3.0-or-later
"""Mutate only a disposable complete table copy; prove final-cell integrity guards."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess


def require(value,message):
    if not value:raise ValueError(message)


def pin(path):
    with path.open('rb') as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def run(args):
    bundle=args.bundle.resolve(strict=True);out=args.out.absolute()
    completion_before=pin(bundle/'COMPLETED.json')
    require(not out.exists() and out.parent.is_dir(),'NEW diagnostic output required')
    require(not out.is_relative_to(bundle) and not bundle.is_relative_to(out),'Diagnostic copy and original bundle must be disjoint')
    out.mkdir();clone=out/'complete-tables';clone.mkdir()
    shutil.copyfile(bundle/'session/effective-request.json',clone/'effective-request.json')
    # Every exported scalar/axis/label remains present. Serialized source RDS is
    # opaque to this direct native audit and is already checked by CLI --verify.
    shutil.copytree(bundle/'session/original',clone/'original',ignore=shutil.ignore_patterns('original-query.rds'))
    classes=out/'probe-classes';classes.mkdir()
    source=Path(__file__).with_name('AzimuthMatrixProbe.java')
    compile_command=[str(args.javac.resolve(strict=True)),'--release','17','-encoding','UTF-8','-cp',str(args.jar.resolve(strict=True)),'-d',str(classes),str(source.resolve(strict=True))]
    p=subprocess.run(compile_command,capture_output=True,text=True,timeout=120)
    require(p.returncode==0,'Probe compilation failed: '+p.stderr)
    command=[str(args.java.resolve(strict=True)),'-Xmx4g','-cp',str(args.jar.resolve(strict=True))+os.pathsep+str(classes),'org.jlinalg.cli.AzimuthMatrixProbe',str(clone)]
    options=dict(capture_output=True,text=True,encoding='utf8',errors='strict',timeout=300)
    if os.name=='nt':options['creationflags']=subprocess.BELOW_NORMAL_PRIORITY_CLASS
    results=[]
    def probe(label,expected):
        p=subprocess.run(command,**options)
        (out/(label+'.stdout')).write_text(p.stdout,encoding='utf8')
        (out/(label+'.stderr')).write_text(p.stderr,encoding='utf8')
        require(p.returncode==expected,'Unexpected actual native exit: '+label+' '+str(p.returncode)+' '+p.stderr)
        require(not (clone/'COMPLETED.json').exists(),'Diagnostic table probes must not admit a workflow')
        results.append(dict(case=label,expected_exit=expected,actual_exit=p.returncode,stderr=p.stderr))
        return p
    baseline=probe('complete-original-tables',0)
    require(json.loads(baseline.stdout)==json.loads((bundle/'NATIVE-AUDIT.json').read_bytes()),'Complete baseline native result differs')
    original=clone/'original'
    def bytes_case(label,path,mutate):
        saved=path.read_bytes();before=pin(path)
        try:path.write_bytes(mutate(saved));probe(label,2)
        finally:path.write_bytes(saved)
        require(pin(path)==before,'Diagnostic restoration differs: '+label)
    def final_double(label,path,mutate):
        before=pin(path)
        with path.open('r+b') as stream:
            stream.seek(-8,2);saved=stream.read(8);stream.seek(-8,2);stream.write(struct.pack('<d',mutate(struct.unpack('<d',saved)[0])))
        try:probe(label,2)
        finally:
            with path.open('r+b') as stream:stream.seek(-8,2);stream.write(saved)
        require(pin(path)==before,'Diagnostic restoration differs: '+label)
    final_double('final-query-score-NaN',original/'scores-celltype.l1/values.f64le',lambda value:float('nan'))
    bytes_case('final-query-label',original/'levels/celltype.l1/predicted-labels.txt',
               lambda raw:b'\n'.join(raw.splitlines()[:-1]+[b'__INVALID_SOURCE_LABEL__'])+b'\n')
    def swap_last(raw):
        rows=raw.splitlines();rows[-1],rows[-2]=rows[-2],rows[-1];return b'\n'.join(rows)+b'\n'
    final_reduction=json.loads((original/'ORIGINAL-COMPLETED.json').read_bytes())['reductions'][-1]
    bytes_case('final-projection-axis-order',original/('reduction-'+final_reduction)/'rows.txt',swap_last)
    bytes_case('final-supplied-feature-constructor-map',original/'supplied-features.txt',
               lambda raw:b'\n'.join(raw.splitlines()[:-1]+[raw.splitlines()[-1]+b'_'])+b'\n')
    final_double('final-query-weight-mass',original/'anchor-weights/x.f64le',lambda value:value+0.25)
    final_double('final-stored-count-noninteger',original/'input-counts/x.f64le',lambda value:value+0.125)
    require(pin(bundle/'COMPLETED.json')==completion_before,'Original completion source changed')
    unchanged=subprocess.run([str(args.java.resolve(strict=True)),'-Xmx4g','-cp',str(args.jar.resolve(strict=True)),
        'org.jlinalg.cli.AzimuthToolsCli','--verify',str(bundle)],**options)
    (out/'original-bundle-after-mutations.stdout').write_text(unchanged.stdout,encoding='utf8')
    (out/'original-bundle-after-mutations.stderr').write_text(unchanged.stderr,encoding='utf8')
    require(unchanged.returncode==0,'Original full bundle no longer verifies: '+unchanged.stderr)
    result=dict(status='PASS_COMPLETE_NATIVE_TABLE_BASELINE_AND_SIX_LAST_POPULATION_CORRUPTION_CONTRACTS',
        producing_jar=pin(args.jar.resolve(strict=True)),probe_source=pin(source),original_bundle_completion=pin(bundle/'COMPLETED.json'),
        complete_original_native_audit=json.loads(baseline.stdout),contracts=results,
        original_bundle_mutated=False,every_mutated_diagnostic_file_restored=True,no_R_or_new_scientific_workflow_executed=True,
        original_full_CLI_verification_after_diagnostic_mutations=unchanged.returncode,
        no_cell_gene_or_numeric_table_subset_used=True,new_family_credit=0,whole_goal_complete=False)
    (out/'CONTRACTS.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(dict(status=result['status'],contracts=len(results))))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['bundle','jar','java','javac','out']:parser.add_argument('--'+name,type=Path,required=True)
    run(parser.parse_args())
