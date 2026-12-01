"""Exercise the actual packaged GWAMA workflow, complete original traces and failure admission."""
import argparse
import base64
import copy
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import zipfile


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def write(path,value):
    path.write_text(json.dumps(value,sort_keys=True,separators=(',',':'))+'\n',encoding='utf8',newline='\n')


def main():
    p=argparse.ArgumentParser()
    for key in ['java','jar','build-dir','runtime','build','reference','out']:p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();jar=a.jar.resolve(strict=True);java=a.java.resolve(strict=True);build_dir=a.build_dir.resolve(strict=True)
    runtime=a.runtime.resolve(strict=True);out=a.out.resolve();assert not out.exists();out.mkdir()
    fixture=json.loads(gzip.decompress(a.reference.read_bytes()));assert len(fixture['cases'])==22
    assert fixture['system']==('Windows' if os.name=='nt' else 'Linux')
    build=json.loads(a.build.read_bytes());assert pin(runtime)==build['binary']==fixture['runtime_binary']
    jar_pin=pin(jar);compiled=[]
    with zipfile.ZipFile(jar) as archive:
        for directory in [build_dir/'classes/java/main/org/jlinalg/cli',build_dir/'classes/java/main/org/jlinalg/meta']:
            for file in sorted(directory.glob('Gwama*.class')):
                name='org/jlinalg/'+directory.name+'/'+file.name
                assert archive.read(name)==file.read_bytes(),name
                compiled.append(dict(member=name,**pin(file)))
    assert len(compiled)>=15
    logs=out/'commands';logs.mkdir();commands=[]

    def run(label,args,expected=0):
        command=[str(java),'-Xmx1g','-cp',str(jar),'org.jlinalg.cli.GwamaToolsCli',*map(str,args)]
        result=subprocess.run(command,capture_output=True,timeout=180)
        number=len(commands);(logs/(str(number)+'-stdout.txt')).write_bytes(result.stdout);(logs/(str(number)+'-stderr.txt')).write_bytes(result.stderr)
        entry=dict(label=label,exit=result.returncode,expected_exit=expected,command=command);commands.append(entry)
        assert result.returncode==expected,(entry,result.stdout.decode(errors='replace')[-1000:],result.stderr.decode(errors='replace')[-6000:])
        if expected:
            assert ('SKIP3' if expected==3 else 'FAIL2').encode() in result.stderr
            if '--out' in args:
                root=Path(args[-1]);assert not (root/'COMPLETED.json').exists()
                assert json.loads((root/'FAILURE.json').read_bytes())['status']==('SKIP3' if expected==3 else 'FAIL2')
                assert (root/'WARNINGS.md').is_file()
        print(json.dumps(dict(label=label,exit=result.returncode)),flush=True)

    private=out/'private-runtime';private.mkdir();executable=private/runtime.name;shutil.copyfile(runtime,executable)
    if os.name!='nt':executable.chmod(0o755)
    record=private/'BUILD.json';shutil.copyfile(a.build,record)
    run('export_separate_preparation',['--export-preparation',out/'preparation'])
    exported=out/'preparation/prepare_reference_runtime.py';assert exported.read_bytes()==Path(__file__).with_name('prepare_reference_runtime.py').read_bytes()
    run('bind_exact_permitted_runtime',['--bind-runtime',executable,'--build-record',record,'--out',out/'binding'])
    binding=out/'binding/runtime-binding.json';inputs=out/'original-inputs';inputs.mkdir();requests=out/'requests';requests.mkdir();analyses=out/'analyses';analyses.mkdir()
    completed=[];total_input=0;total_numeric=0
    for index,c in enumerate(fixture['cases']):
        input_dir=inputs/c['name'];input_dir.mkdir();cohorts=[]
        for i,entry in enumerate(c['cohorts']):
            file=input_dir/('original-'+str(i));file.write_bytes(base64.b64decode(entry['raw_base64']))
            cohorts.append(dict(label=entry['label'],file=str(file),reader=entry['reader'],sex=entry['sex']))
        marker_map=None
        if c['marker_map_base64'] is not None:
            file=input_dir/'marker.map';file.write_bytes(base64.b64decode(c['marker_map_base64']));marker_map=str(file)
        request=dict(schema_version=1,operation='GWAMA222_COMPLETE_COHORT',edition='2.2.2',runtime=str(binding),cohorts=cohorts,marker_map=marker_map,
            options=c['options'],diagnostic_policy='retain-source-decisions',capacities=dict(maximum_input_bytes=64_000_000,maximum_decoded_bytes=64_000_000,maximum_input_rows=100_000,
            maximum_markers=10_000,maximum_cohorts=100,maximum_line_bytes=1_000_000,maximum_output_rows=100_000,maximum_output_bytes=128_000_000,maximum_member_bytes=64_000_000,maximum_files=1000,timeout_seconds=120))
        file=requests/(str(index)+'.json');write(file,request);root=analyses/c['name']
        run('complete_original_'+c['name'],['--request',file,'--out',root])
        marker=json.loads((root/'COMPLETED.json').read_bytes());assert marker['producer']==jar_pin
        for name,raw in c['source_files'].items():assert (root/'source/worker'/name).read_bytes()==base64.b64decode(raw),(c['name'],name)
        summary=json.loads((root/'native/SUMMARY.json').read_bytes());assert summary['complete_input_rows']==c['complete_input_rows']
        run('native_verify_'+c['name'],['--verify',root])
        completed.append(dict(name=c['name'],summary=summary,source_files={name:pin(root/'source/worker'/name) for name in c['source_files']},request=request,capture=root))
        total_input+=summary['complete_input_rows'];total_numeric+=summary['numeric_cells_compared']
    assert total_input==8836 and total_numeric>12000
    run('fresh_complete_original_replay',['--replay-original',completed[0]['capture'],'--runtime',binding,'--out',out/'replay'])
    replay=json.loads((out/'replay/REPLAY-COMPARISON.json').read_bytes());assert replay['source_reexecuted'] and len(replay['complete_files_compared'])==11

    hidden_inputs=out/'temporarily-hidden-inputs';hidden_exe=private/(runtime.name+'.temporarily-hidden')
    inputs.rename(hidden_inputs);executable.rename(hidden_exe)
    try:run('native_verify_without_original_paths_or_runtime',['--verify',completed[0]['capture']])
    finally:hidden_inputs.rename(inputs);hidden_exe.rename(executable)

    negatives=out/'negative';negatives.mkdir()
    def negative(label,expected,change):
        request=copy.deepcopy(completed[0]['request']);change(request);file=requests/('negative-'+label+'.json');write(file,request)
        run(label,['--request',file,'--out',negatives/label],expected)
    negative('missing_runtime_skip3',3,lambda r:r.update(runtime=str(out/'MISSING.json')))
    negative('historical_21_never_substituted_skip3',3,lambda r:r.update(edition='2.1'))
    negative('unsupported_reader_skip3',3,lambda r:r['cohorts'][0].update(reader='bam'))
    negative('missing_cohort_skip3',3,lambda r:r['cohorts'][0].update(file=str(out/'MISSING.txt')))
    def gc_filter(r):
        r['options']['input_genomic_control']=True;r['options']['filters']=[dict(column='INFO',operator='<',value=.1)]
    negative('uninitialized_source_gc_filter_profile_skip3',3,gc_filter)
    negative('source_errors_explicit_reject_fail2',2,lambda r:r.update(diagnostic_policy='reject-source-errors'))
    for key,value in [('maximum_input_bytes',10),('maximum_decoded_bytes',10),('maximum_input_rows',5),('maximum_markers',2),('maximum_cohorts',2),('maximum_line_bytes',10),('maximum_output_rows',5),('maximum_output_bytes',1000),('maximum_member_bytes',100),('maximum_files',2)]:
        negative('whole_population_capacity_'+key+'_fail2',2,lambda r,k=key,v=value:r['capacities'].update({k:v}))
    for label,last in [('nan_suffix','NaN'),('atof_prefix_suffix','0.2garbage')]:
        file=out/(label+'.txt');file.write_bytes(base64.b64decode(fixture['cases'][0]['cohorts'][0]['raw_base64'])+('late A C + .2 100 '+last+' .1 0 .9\n').encode())
        negative(label+'_fail2',2,lambda r,f=file:r['cohorts'][0].update(file=str(f)))
    file=out/'mandatory-final-gzip.txt';file.write_bytes(gzip.compress(b'MARKERNAME EA NEA BETA SE\nx A C .2 .1\n',mtime=0))
    negative('unrecognized_final_gzip_mandatory_header_fail2',2,lambda r:r['cohorts'][0].update(file=str(file),reader='gz'))
    file=out/'sample-overflow.txt';file.write_bytes(b'MARKERNAME EA NEA BETA SE N\nx A C .1 .1 2147483648\n')
    negative('source_integer_overflow_fail2',2,lambda r:r['cohorts'][0].update(file=str(file),reader='plain'))
    file=out/'sample-sum-overflow.txt';file.write_bytes(b'MARKERNAME EA NEA BETA SE N\nx A C .1 .1 2000000000\n')
    def overflow(r):
        for c in r['cohorts']:c.update(file=str(file),reader='plain')
    negative('source_sample_sum_overflow_fail2',2,overflow)
    file=out/'gc-format-overflow.txt';file.write_bytes(b'MARKERNAME EA NEA BETA SE\nx A C 1000 .1\ny A C 1000 .1\n')
    def gc_overflow(r):
        r['options']['input_genomic_control']=True
        for c in r['cohorts']:c.update(file=str(file),reader='plain')
    negative('source_gc_sprintf_buffer_overflow_fail2',2,gc_overflow)
    assert not (negatives/'source_gc_sprintf_buffer_overflow_fail2/source').exists()
    def undefined_sex(r):
        item=next(x for x in completed if x['name']=='sex_random_even_gc');request=copy.deepcopy(item['request'])
        for i,c in enumerate(request['cohorts']):
            target=out/('short-sex-'+str(i)+'.txt');target.write_bytes(b'\n'.join(Path(c['file']).read_bytes().splitlines()[:3])+b'\n');c['file']=str(target)
        r.clear();r.update(request)
    negative('undefined_two_marker_sex_gc_fail2',2,undefined_sex)
    file=out/'unsupported-encoding.txt';file.write_bytes(b'MARKERNAME EA NEA BETA SE\nx A C .2 .1\n'+bytes([255]))
    negative('unsupported_source_encoding_skip3',3,lambda r:r['cohorts'][0].update(file=str(file),reader='plain'))

    # Update the public digest inventory after malicious changes: semantic verification must still reject them.
    for label in ['forged_source_effect','forged_native_contribution','dropped_final_source_marker']:
        root=negatives/label;shutil.copytree(completed[0]['capture'],root)
        if label=='forged_native_contribution':
            file=root/'native/contributions.jsonl';file.write_bytes(b'{}\n')
        else:
            file=root/'source/worker/original.out';lines=file.read_text().splitlines()
            if label=='dropped_final_source_marker':lines.pop()
            else:
                cells=lines[1].split('\t');cells[4]='123.000000';lines[1]='\t'.join(cells)
            file.write_text('\n'.join(lines)+'\n',encoding='ascii',newline='\n')
        marker_file=root/'COMPLETED.json';marker=json.loads(marker_file.read_bytes());marker['files'][file.relative_to(root).as_posix()]=pin(file);write(marker_file,marker)
        run(label+'_native_verify_fail2',['--verify',root],2)
    original=pin(executable);raw=executable.read_bytes();executable.write_bytes(raw[:-1]+bytes([raw[-1]^1]))
    try:negative('changed_bound_binary_fail2',2,lambda r:None)
    finally:executable.write_bytes(raw)
    assert pin(executable)==original and pin(jar)==jar_pin
    report=dict(schema_version=1,status='PASS_COMPLETE_PACKAGED_GWAMA_WORKFLOW_CONTROLS',system=fixture['system'],producer=jar_pin,compiled_classes_matching_jar=compiled,
        cases=[dict(name=x['name'],summary=x['summary'],source_files=x['source_files']) for x in completed],complete_input_rows=total_input,numeric_cells_compared=total_numeric,
        commands=commands,fresh_replay=replay,reference=pin(a.reference),source_runtime=pin(runtime),source_build_record=build,author_recipe_reproduced=False,whole_goal_complete=False)
    write(out/'SUMMARY.json',report);print(json.dumps(dict(status=report['status'],cases=len(completed),complete_input_rows=total_input,numeric_cells_compared=total_numeric,commands=len(commands))))


if __name__=='__main__':main()
