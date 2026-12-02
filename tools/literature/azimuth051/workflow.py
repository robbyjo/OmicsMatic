# SPDX-License-Identifier: GPL-3.0-or-later
"""Supervise one original complete Azimuth RNA mapping; never install software."""
import argparse
import datetime
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import time

from bind_runtime import PROFILE, environment, pin, require, verify, write


class Unavailable(Exception):
    pass


ACTION = ('Missing/forbidden exact runtime, prepared inputs or the explicit public homology-network capability: '
    'SKIP3/exit3; skip dependent analysis and complete separate permitted setup. '
    'Invalid/changed data, integrity, process, whole-cohort capacity or numerical failure: FAIL2/exit2; '
    'no completed prefix. Read WARNINGS.md/FAILURE.json, original.stderr and original/ORIGINAL-WARNINGS.txt. '
    'Preserve original inputs, producing JAR and source outputs; fix the named cause using NEW paths and whole-cohort capacities. '
    'Do not patch namespaces, change editions silently, remove cells or apply custom identifier/nonfinite repairs. '
    'The explicit counts-dgC-original-constructor profile retains original Seurat underscore/pipe-to-dash behavior with all before/after IDs and complete unchanged numeric slots recorded in CONSTRUCTOR.json. '
    'The unchanged original method reads the public homologs.rds URL; matching pre/post reads do not authenticate its intervening wire bytes. '
    'Original gene conversion can change the gene population; its axes/counts remain explicit. '
    'Java audits exported scores/populations/projections; it does not independently fit anchors, SCT, gene conversion or UMAP. '
    'No historical paper reference/version, author QC/label merging, ADT/ATAC workflow or biological result is inferred. Keep WSL disabled.')


def regular(path):
    require(path.is_absolute() and path == path.resolve(strict=True) and path.is_file() and not path.is_symlink(),
            'Canonical complete unlinked regular input required: '+str(path))


def capture(source, target, maximum):
    regular(source)
    expected=pin(source)
    require(expected['bytes'] <= maximum,'Whole input exceeds declared file_gib; provision capacity without subsetting: '+str(source))
    shutil.copyfile(source,target)
    require(pin(target)==expected==pin(source),'Input changed during complete capture: '+str(source))
    return dict(original=str(source),**expected)


def inventory(root, file_limit, workspace_limit):
    rows={};total=0
    for directory, dirs, files in os.walk(root,followlinks=False):
        for name in dirs:
            require(not (Path(directory)/name).is_symlink(),'Linked result directories refused')
        for name in files:
            path=Path(directory)/name;regular(path)
            expected=pin(path);total+=expected['bytes']
            require(expected['bytes']<=file_limit and total<=workspace_limit,'Complete output exceeds declared file/workspace capacity')
            rows[str(path.relative_to(root))]=expected
    return dict(sorted(rows.items()))


def execute(request_path,out):
    request_path=request_path.resolve(strict=True);regular(request_path)
    request=json.loads(request_path.read_bytes())
    expected={'runtime','runtime_binding','query_rds','reference_dir','homolog_table_rds','input_profile','random_seed','allow_reference_network','limits'}
    require(set(request)==expected,'Exact typed RNA request fields required')
    if request['input_profile'] not in ['counts-dgC-original-constructor','trusted-Seurat-RDS']:
        raise Unavailable('Explicit supported input_profile required: counts-dgC-original-constructor or trusted-Seurat-RDS')
    require(type(request['random_seed']) is int and 0<=request['random_seed']<=2147483647,'Explicit R integer seed required')
    if request['allow_reference_network'] is not True:
        raise Unavailable('Explicit allow_reference_network:true required for the unchanged original homology-table read')
    if sys.platform!='linux' or os.uname().machine!='x86_64' or sys.version_info[:2]!=(3,12):
        raise Unavailable('Existing allowed native Linux x86_64 Python3.12/R4.6.2 provider required')
    limits=request['limits'];require(set(limits)=={'memory_gib','wall_seconds','workspace_gib','file_gib','cpus'},'Complete explicit whole-cohort limits required')
    for name,value in limits.items():
        require(type(value) is int and value>=1,'Positive exact integer limit required: '+name)
    require(limits['memory_gib']<=1024 and limits['wall_seconds']<=604800 and limits['workspace_gib']<=1024
        and limits['file_gib']<=limits['workspace_gib'] and limits['cpus']<=8,'Declared bounded whole-cohort limits exceeded')
    runtime=Path(request['runtime']);binding_path=Path(request['runtime_binding'])
    if not runtime.is_dir() or not binding_path.is_file():
        raise Unavailable('Explicit complete private original runtime/binding missing; finish separate permitted setup')
    require(runtime==runtime.resolve(strict=True),'Canonical native runtime root required')
    regular(binding_path);binding=json.loads(binding_path.read_bytes());verify(runtime,binding)
    rscript=Path(binding['rscript'])
    require(binding['profile']==PROFILE and rscript.is_file(),'Exact original bound R provider required')
    out=out.absolute();require(out==out.resolve() and not out.exists() and out.parent.is_dir(),'NEW canonical session output required')
    require(not out.is_relative_to(runtime) and not runtime.is_relative_to(out),'Owned output and original runtime must be disjoint')
    query=Path(request['query_rds']);reference=Path(request['reference_dir']);homology=Path(request['homolog_table_rds'])
    inputs=[query,reference/'ref.Rds',reference/'idx.annoy',homology,binding_path,request_path]
    for path in inputs:
        if not path.is_file():raise Unavailable('Complete prepared input missing: '+str(path))
        regular(path);require(not path.is_relative_to(out) and not out.is_relative_to(path),'Owned output must be disjoint from every source input')
    gib=1024**3;available=dict(x.split(':',1) for x in Path('/proc/meminfo').read_text().splitlines())
    require(int(available['MemAvailable'].split()[0])*1024>=(limits['memory_gib']+2)*gib,'Insufficient available whole-cohort RAM plus2GiB reserve; provision capacity, do not remove cells')
    require(shutil.disk_usage(out.parent).free>=(limits['workspace_gib']+20)*gib,'Insufficient declared whole-workspace disk plus20GiB reserve')
    affinity=sorted(os.sched_getaffinity(0));require(limits['cpus']<=len(affinity),'Declared CPUs exceed current allowed host affinity')
    out.mkdir(mode=0o700);(out/'inputs').mkdir();(out/'inputs/reference').mkdir();(out/'tmp').mkdir()
    (out/'WARNINGS.md').write_text('# Azimuth warnings and required actions\n\n'+ACTION+'\n',encoding='utf8')
    write(out/'effective-request.json',request)
    captured={}
    for source,name in [(query,'query.rds'),(reference/'ref.Rds','reference/ref.Rds'),
                        (reference/'idx.annoy','reference/idx.annoy'),(homology,'homologs.rds')]:
        captured[name]=capture(source,out/'inputs'/name,limits['file_gib']*gib)
    write(out/'CAPTURED-INPUTS.json',captured)
    capture(binding_path,out/'runtime-binding.json',64*1024**2)
    capture(request_path,out/'original-request.json',4*1024**2)
    for name in ['map.R','workflow.py','bind_runtime.py']:
        capture(Path(__file__).resolve().parent/name,out/name,4*1024**2)
    env=environment(runtime);env['TMPDIR']=str(out/'tmp')
    command=[str(rscript),'--vanilla',str(out/'map.R'),str(out)]
    write(out/'COMMAND.json',dict(argv=command,environment=env,cwd=str(out),cpu_affinity=affinity[:limits['cpus']],
        nice_increment=15,per_process_address_space_limit=limits['memory_gib']*gib,wall_seconds=limits['wall_seconds'],
        original_source_or_namespace_modified=False,software_install_allowed=False,
        explicit_public_homology_network_read_allowed=True,OS_network_sandbox_enforced=False))
    def owned_limits():
        os.nice(15);os.sched_setaffinity(0,affinity[:limits['cpus']])
        resource.setrlimit(resource.RLIMIT_AS,(limits['memory_gib']*gib,limits['memory_gib']*gib))
        os.umask(0o077)
    started=time.monotonic()
    with (out/'original.stdout').open('xb') as stdout,(out/'original.stderr').open('xb') as stderr:
        process=subprocess.Popen(command,cwd=out,env=env,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,
            start_new_session=True,preexec_fn=owned_limits)
        start_ticks=Path('/proc/'+str(process.pid)+'/stat').read_text().rsplit(')',1)[1].split()[19]
        write(out/'PROCESS.json',dict(pid=process.pid,start_ticks=start_ticks,owner_uid=os.getuid(),session_id=process.pid,
            started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
        try:
            while process.poll() is None:
                require(time.monotonic()-started<=limits['wall_seconds'],'Whole-cohort wall time exceeded; no result prefix admitted')
                total=0
                for directory,dirs,names in os.walk(out,followlinks=False):
                    for name in names:
                        path=Path(directory)/name
                        if path.exists():
                            size=path.stat().st_size;total+=size
                            require(size<=limits['file_gib']*gib,'Whole original file exceeds file_gib; no truncation admitted')
                require(total<=limits['workspace_gib']*gib,'Whole original output exceeds workspace_gib; no truncation admitted')
                time.sleep(2)
            require(process.returncode==0,'Original Azimuth process failed with exit '+str(process.returncode))
        finally:
            if process.poll() is None:
                # Only the exact child session created above; never a broad process-name match.
                os.killpg(process.pid,signal.SIGTERM)
                try:process.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid,signal.SIGKILL);process.wait(timeout=15)
    verify(runtime,binding)
    for name,expected_pin in captured.items():
        wanted={k:expected_pin[k] for k in ['bytes','sha256']}
        require(pin(out/'inputs'/name)==wanted==pin(Path(expected_pin['original'])),'Original/captured input changed during complete mapping')
    original=json.loads((out/'original/ORIGINAL-COMPLETED.json').read_bytes())
    require(original['status']=='COMPLETE_ORIGINAL_AZIMUTH051_RNA_MAPPING_EXPORT_ONLY' and original['input_cells']==original['output_cells'],
            'Complete original whole-query export required')
    write(out/'COMPLETED.json',dict(status='COMPLETE_ORIGINAL_AZIMUTH051_PROCESS_AND_CAPTURE_ONLY',
        original=original,files=inventory(out,limits['file_gib']*gib,limits['workspace_gib']*gib),
        native_audit_still_required=True,software_download_or_install_executed=False,
        explicit_public_homology_table_network_read=True,whole_goal_complete=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    def interrupted(signum, frame):
        raise InterruptedError('Owned original Azimuth analysis interrupted by signal '+str(signum))
    signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted)
    try:
        execute(args.request,args.out)
        print('COMPLETE_ORIGINAL_PROCESS_ONLY_REQUIRE_OUTER_JAVA_NATIVE_AUDIT')
    except Exception as error:
        code=3 if isinstance(error,Unavailable) else 2
        message=('SKIP3_DEPENDENT_AZIMUTH_ANALYSIS_SKIPPED: ' if code==3 else 'FAIL2_NO_COMPLETE_AZIMUTH_RESULT: ')+str(error)
        if args.out.is_dir():
            try:write(args.out/'FAILURE.json',dict(status=message,required_action=ACTION))
            except Exception:pass
        print(message+'\nREQUIRED ACTION: '+ACTION,file=sys.stderr)
        sys.exit(code)
