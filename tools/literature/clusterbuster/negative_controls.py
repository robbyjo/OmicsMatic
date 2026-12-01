"""Real packaged original-scanner refusals, owned timeout and resealed native-table controls."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

from generate_reference import matrix


def load(path):return json.loads(path.read_bytes())


def save(path,value):
    with path.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(value,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['java','jar','control','out']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    for name in ['java','jar','control','out']:setattr(a,name,getattr(a,name).resolve())
    a.out.mkdir();base=a.control/'format-5';template=load(base/'request.json');cases=[]
    cmd=[str(a.java),'-Xmx1g','-cp',str(a.jar),'org.jlinalg.cli.ClusterBusterToolsCli']
    def invoke(name,args,expected,cause,result,saved=False):
        r=subprocess.run(cmd+list(map(str,args)),capture_output=True,timeout=180)
        (a.out/(name+'.stdout')).write_bytes(r.stdout);(a.out/(name+'.stderr')).write_bytes(r.stderr)
        text=r.stderr.decode('utf8',errors='replace')
        assert r.returncode==expected,(name,r.returncode,text[-4000:])
        assert ('SKIP3' if expected==3 else 'FAIL2') in text and 'REQUIRED ACTION' in text
        assert cause.lower() in text.lower(),(name,cause,text[-4000:])
        if not saved:assert not (result/'COMPLETED.json').exists(),name
        ledgers=list((result/'source').glob('group-*/PROCESS.json'))
        processes=[load(path) for path in ledgers] if not saved else []
        owned=[r for process in processes for r in process.get('owned_processes',[])]
        assert all(not r['same_identity_alive'] for r in owned)
        record=dict(case=name,expected_exit=expected,actual_exit=r.returncode,intended_cause=cause,
            original_worker_started=bool(processes),historical_process_ledger_present=bool(saved and ledgers),
            observed_owned_processes=owned,complete_result_admitted=False,saved_verification_refusal=saved)
        cases.append(record);print(json.dumps(record),flush=True)
    def request_case(name,change,expected,cause):
        work=a.out/name;work.mkdir();r=copy.deepcopy(template);change(r,work);save(work/'request.json',r)
        invoke(name,['--request',work/'request.json','--out',work/'capture'],expected,cause,work/'capture')
    request_case('missing-runtime',lambda r,w:r.update(runtime=str(w/'absent.json')),3,'missing')
    request_case('method-substitution',lambda r,w:r.update(operation='GENERIC_INDEPENDENT_PWM_SUM'),3,'Unsupported Cluster-Buster operation')
    request_case('missing-fasta',lambda r,w:r.update(fasta=str(w/'absent.fa')),3,'sequence input is missing')
    request_case('whole-sequence-population',lambda r,w:r['capacities'].update(maximum_sequences=2),2,'sequence')
    def groups(r,w):r['groups']*=2;r['capacities']['maximum_groups']=1
    request_case('whole-group-population',groups,2,'motif-group capacity')
    request_case('whole-motif-population',lambda r,w:r['capacities'].update(maximum_motifs=1),2,'motif population capacity')
    request_case('whole-scan-work-population',lambda r,w:r['capacities'].update(maximum_scan_cells=1),2,'scan-cell capacity')
    def empty(r,w):
        path=w/'late-empty.fa';path.write_bytes(Path(r['fasta']).read_bytes()+b'\n>late-empty\n');r['fasta']=str(path)
    request_case('late-empty-sequence',empty,2,'at least 1 bp')
    def incomplete(r,w):
        path=w/'incomplete.cb';path.write_bytes(Path(r['groups'][0]['matrices']).read_bytes()+b'>broken\n100 0\n');r['groups'][0]['matrices']=str(path)
    request_case('original-accepts-incomplete-matrix-prefix',incomplete,2,'Incomplete original four-value motif row')
    def nonfinite(r,w):
        path=w/'nonfinite.cb';path.write_bytes(Path(r['groups'][0]['matrices']).read_bytes().replace(b'100',b'NaN',1));r['groups'][0]['matrices']=str(path)
    request_case('nonfinite-matrix',nonfinite,2,'nonfinite original float32 matrix value')
    def encoding(r,w):
        path=w/'unsupported.fa';path.write_bytes(Path(r['fasta']).read_bytes()+b'\xff');r['fasta']=str(path)
    request_case('unsupported-input-encoding',encoding,3,'requires ASCII inputs')
    request_case('whole-output-row-capacity',lambda r,w:r['capacities'].update(maximum_output_rows=1),2,'output-row capacity')
    def runtime(r,w,profile):
        binding=load(Path(r['runtime']))
        if profile:binding['profile']='UNQUALIFIED_OTHER_SCANNER'
        else:
            src=Path(binding['executable']);copy_path=w/src.name;shutil.copy2(src,copy_path)
            with copy_path.open('ab') as stream:stream.write(b'\0')
            binding['executable']=str(copy_path)
        save(w/'binding.json',binding);r['runtime']=str(w/'binding.json')
    request_case('unsupported-runtime-profile',lambda r,w:runtime(r,w,True),3,'Unsupported Cluster-Buster source binding')
    request_case('modified-bound-runtime',lambda r,w:runtime(r,w,False),2,'executable changed')
    def timeout(r,w):
        fa=w/'deadline.fa';fa.write_text('>complete large timeout population\n'+'ACGT'*1_250_000+'\n',encoding='ascii',newline='\n')
        cb=w/'deadline.cb';cb.write_text(''.join(matrix('m'+str(i),'ACGT'*10) for i in range(32)),encoding='ascii',newline='\n')
        r['fasta']=str(fa);r['groups']=[dict(label='complete timeout group',matrices=str(cb))];r['capacities']['timeout_seconds']=1
    request_case('actual-owned-original-timeout',timeout,2,'timed out')
    assert cases[-1]['original_worker_started'] and cases[-1]['observed_owned_processes']
    def reseal(root,name):
        path=root/name;raw=path.read_bytes();marker=load(root/'COMPLETED.json');marker['files'][name]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
        (root/'COMPLETED.json').write_text(json.dumps(marker),encoding='utf8',newline='\n')
    tamper=a.out/'resealed-native-table';shutil.copytree(base/'capture',tamper)
    path=tamper/'native/group-0.json';table=load(path);table['source_rows_or_lines'][0]['printed_score']+=1
    path.write_text(json.dumps(table),encoding='utf8',newline='\n');reseal(tamper,'native/group-0.json')
    invoke('resealed-native-table',['--verify',tamper],2,'semantic value differs',tamper,True)
    trace=a.out/'resealed-missing-original-sequence';shutil.copytree(base/'capture',trace)
    (trace/'source/group-0/worker/stderr.log').write_bytes(b'')
    reseal(trace,'source/group-0/worker/stderr.log')
    invoke('resealed-missing-original-sequence',['--verify',trace],2,'sequence trace differs',trace,True)
    candidate=a.out/'candidate-only';shutil.copytree(base/'capture',candidate,ignore=shutil.ignore_patterns('COMPLETED.json'))
    shutil.copyfile(base/'capture/COMPLETED.json',candidate/'CANDIDATE.json')
    invoke('candidate-only',['--verify',candidate],2,'COMPLETED.json',candidate,True)
    existing=a.out/'existing-output';existing.mkdir();(existing/'unique.txt').write_bytes(b'keep exact bytes')
    invoke('existing-output',['--request',base/'request.json','--out',existing],2,'FileAlreadyExistsException',existing)
    assert (existing/'unique.txt').read_bytes()==b'keep exact bytes'
    summary=dict(schema_version=1,status='PASS_REAL_PACKAGED_CLUSTERBUSTER_SKIPS_FAILURES_AND_TAMPER_REFUSALS',cases=cases,
        actual_original_worker_timeout=True,all_observed_owned_processes_closed=True,original_source_patched=False,
        author_recipe_reproduced=False,whole_goal_complete=False)
    save(a.out/'SUMMARY.json',summary);print(json.dumps(dict(status=summary['status'],cases=len(cases))),flush=True)


if __name__=='__main__':main()
