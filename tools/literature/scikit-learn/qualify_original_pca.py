"""Qualify one packaged PCA JAR against already computed release-specific original fits."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from compare_original_pca import compare


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    files={}
    for folder in args.matrix_dir:
        for path in folder.rglob('*'):
            if path.is_file() and (path.name.endswith('.tsv') or path.name.endswith('.tsv.gz')):
                with path.open('rb') as stream:
                    if path.suffix=='.gz' or stream.read(7)==b'sample\t':
                        files[sha(path)]=path
    reports={}
    for version,reference in [('1.3.2',args.reference_132),('1.7.1',args.reference_171)]:
        cases={}
        for directory in sorted(p for p in reference.iterdir() if (p/'source.json').is_file()):
            src=json.loads((directory/'source.json').read_bytes())
            if src['version']!=version or src['solver']!='full' or src['whiten']:
                raise ValueError('Scope or original version mismatch')
            x=files[src['input_sha256']]
            dest=args.out/(version+'-'+directory.name)
            cmd=[args.java,'-Xmx1400m','-XX:ActiveProcessorCount=2','-jar',str(args.jar.resolve()),'sklearn','pca',
                 '--reference-version',version,'--matrix',str(x.resolve()),'--out',str(dest.resolve()),'--no-config','--no-log']
            if src['requested_components'] is not None:
                cmd+=['--components',str(src['requested_components'])]
            if src['requested_variance'] is not None:
                cmd+=['--variance',str(src['requested_variance'])]
            cp=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            (args.out/(version+'-'+directory.name+'.log')).write_text(cp.stdout)
            if cp.returncode!=0:
                raise RuntimeError(f'Packaged PCA exited {cp.returncode} on {version} {directory.name}: '+cp.stdout[-1200:])
            try:
                cases[directory.name]=compare(directory,dest)
            except Exception as exc:
                raise ValueError(f'{version} {directory.name}: {exc}') from exc
        reports[version]=cases
    summary=dict(status='passed',jar_sha256=sha(args.jar),native_command='sklearn pca',
                 profiles=list(reports),direct_cases=sum(len(c) for c in reports.values()),
                 opposite_signed_extremum_ties=sum(r['opposite_signed_extremum_ties'] for cases in reports.values() for r in cases.values()),
                 reference_runner_sha256=sha(Path(__file__).with_name('original_pca.py')),
                 comparison_script_sha256=sha(Path(__file__).with_name('compare_original_pca.py')),
                 driver_sha256=sha(Path(__file__)),cases=reports)
    if summary['opposite_signed_extremum_ties']:
        summary['status']='passed_with_reported_orientation_ties'
    return summary


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--java',default='java')
    cli.add_argument('--jar',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--matrix-dir',type=Path,required=True,action='append')
    cli.add_argument('--reference-132',type=Path,required=True)
    cli.add_argument('--reference-171',type=Path,required=True)
    args=cli.parse_args()
    result=run(args)
    (args.out/'verified.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
