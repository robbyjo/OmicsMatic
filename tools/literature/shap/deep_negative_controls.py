"""Exercise real packaged skips, intended failures and saved-result tamper rejection."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


MAIN = 'org.jlinalg.cli.DeepShapToolsCli'


def load(path):
    return json.loads(path.read_bytes())


def save(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(value, stream, indent=2); stream.write('\n')


def run(args):
    import h5py
    output = args.out.resolve(); output.mkdir(exist_ok=False)
    original = args.control.resolve()/'linear-multioutput'
    template = load(original/'request.json')
    command = [str(args.java.resolve()), '-Xmx1g', '-cp', str(args.jar.resolve()), MAIN]
    cases = []

    def invoke(name, parameters, expected, cause, result_path, saved=False):
        completed = subprocess.run(command+list(map(str, parameters)), capture_output=True, timeout=1800)
        (output/(name+'.stdout.txt')).write_bytes(completed.stdout)
        (output/(name+'.stderr.txt')).write_bytes(completed.stderr)
        stderr = completed.stderr.decode(errors='replace')
        assert completed.returncode == expected, (name, completed.returncode, stderr[-3000:])
        assert ('SKIP3' if expected == 3 else 'FAIL2') in stderr and 'REQUIRED ACTION' in stderr
        if not saved:
            assert not (result_path/'COMPLETED.json').exists(), name
        failure = load(result_path/'source/SOURCE-FAILURE.json') if (result_path/'source/SOURCE-FAILURE.json').exists() else None
        combined = stderr + (failure['error'] if failure else '')
        assert cause.lower() in combined.lower(), (name, cause, combined[-3000:])
        process = load(result_path/'PROCESS.json') if not saved and (result_path/'PROCESS.json').exists() else None
        if process:
            assert all(not row['same_identity_alive'] for row in process['owned_processes']), name
        record = dict(case=name, expected_exit=expected, actual_exit=completed.returncode, intended_cause=cause,
                      source_failure=failure, original_worker_started=bool(process),
                      historical_process_ledger_present=bool(saved and (result_path/'PROCESS.json').exists()),
                      observed_owned_processes=process['owned_processes'] if process else [],
                      complete_result_admitted=False, saved_verification_refusal=saved)
        cases.append(record); print(json.dumps(record), flush=True)

    def request_case(name, change, expected, cause):
        work = output/name; work.mkdir(); request = copy.deepcopy(template); change(request, work)
        save(work/'request.json', request)
        invoke(name, ['--request', work/'request.json', '--out', work/'capture'], expected, cause, work/'capture')

    request_case('missing-runtime', lambda r, w: r.update(runtime=str(w/'absent-runtime.json')), 3, 'missing')
    request_case('method-substitution', lambda r, w: r.update(operation='INTERVENTIONAL_TREE_SHAP'), 3, 'Unsupported attribution')
    request_case('incomplete-ten-folds', lambda r, w: r.update(averaging='P067_TEN_FOLDS', models=(r['models']*5)[:-1]), 2, 'complete ten-fold')
    request_case('whole-row-capacity', lambda r, w: r['capacities'].update(maximum_rows=5), 2, 'row capacity')
    request_case('whole-reference-capacity', lambda r, w: r['capacities'].update(maximum_reference_cells=40799), 2, 'reference/output population')
    request_case('complete-output-axis', lambda r, w: r.update(output_names=['only one output']), 2, 'dimensions differ')

    def bad_base(r, work):
        text = Path(r['fasta']).read_text(); path=work/'invalid.fa'
        with path.open('x', encoding='utf8', newline='\n') as stream: stream.write(text[:-2]+'-\n')
        r['fasta']=str(path)
    request_case('invalid-late-base', bad_base, 2, 'Unsupported original FASTA character')

    def lambda_class(r, work):
        model = load(Path(r['models'][0]['architecture']))
        model['config']['layers'][-1]['class_name']='Lambda'
        save(work/'unsupported.json', model); r['models'][0]['architecture']=str(work/'unsupported.json')
    request_case('unsupported-model-code', lambda_class, 3, 'Unsupported custom/serialized model class')

    def weight_change(r, work, external):
        path=work/'weights.h5'; shutil.copyfile(r['models'][0]['weights'], str(path))
        with h5py.File(str(path),'a') as archive:
            if external: archive['outside']=h5py.ExternalLink('missing-external.h5','/weights')
            else:
                datasets=[]; archive.visititems(lambda name, obj: datasets.append(obj) if isinstance(obj,h5py.Dataset) and obj.size else None)
                target=datasets[0]; value=target[()]; value.flat[0]=float('nan'); target[...]=value
        r['models'][0]['weights']=str(path)
    request_case('external-weight-link', lambda r,w: weight_change(r,w,True), 3, 'self-contained')
    request_case('nonfinite-original-weights', lambda r,w: weight_change(r,w,False), 2, 'nonfinite')

    def deadline(r, work):
        r['models']=r['models']*5; r['capacities']['timeout_seconds']=1
    request_case('owned-original-timeout', deadline, 2, 'timed out')
    assert cases[-1]['original_worker_started'] and cases[-1]['observed_owned_processes']

    tampered=output/'resealed-native-output'; shutil.copytree(str(original/'capture'),str(tampered))
    path=tampered/'native/contributions-mean.f64le'; data=bytearray(path.read_bytes());data[0]^=1;path.write_bytes(data)
    marker=load(tampered/'COMPLETED.json');marker['files']['native/contributions-mean.f64le'] = dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    with (tampered/'COMPLETED.json').open('w',encoding='utf8',newline='\n') as stream:json.dump(marker,stream)
    invoke('resealed-native-output', ['--verify',tampered], 2, 'semantic value differs',tampered,True)
    candidate=output/'candidate-only';shutil.copytree(str(original/'capture'),str(candidate),ignore=shutil.ignore_patterns('COMPLETED.json'))
    shutil.copyfile(str(original/'capture/COMPLETED.json'),str(candidate/'CANDIDATE.json'))
    invoke('candidate-only', ['--verify',candidate], 2, 'COMPLETED.json',candidate,True)
    existing=output/'existing-output';existing.mkdir();(existing/'unique.txt').write_bytes(b'keep exact bytes')
    invoke('existing-output',['--request',original/'request.json','--out',existing],2,'FileAlreadyExistsException',existing)
    assert (existing/'unique.txt').read_bytes()==b'keep exact bytes'
    result=dict(status='PASS_REAL_PACKAGED_GENOMIC_SKIPS_FAILURES_AND_TAMPER_REFUSALS',cases=cases,
                actual_original_worker_timeout=True, all_observed_owned_processes_closed=True,
                original_source_patched=False, author_recipe_reproduced=False, whole_goal_complete=False)
    save(output/'SUMMARY.json',result)
    print(json.dumps(dict(status=result['status'],cases=len(cases))),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['java','jar','control','out']:parser.add_argument('--'+name,type=Path,required=True)
    run(parser.parse_args())
