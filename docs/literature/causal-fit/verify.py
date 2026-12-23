"""Compare the R046 solver profile on a small synthetic graph using direct upstream calls."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def read(file):
    with file.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def check(ok, message):
    if not ok:
        raise ValueError(message)


REFERENCE = """
import sys
sys.modules['gurobipy'] = None
import numpy as np
import pandas as pd
import liana as li
from pathlib import Path
import json
edges = pd.read_table('network')
inputs = {'A': 1.0}
outputs = {'D': -1.0, 'E': 1.0}
weights = {'B': .8, 'C': .9, 'F': .1, 'H': .01}
g = li.mt.build_prior_network(edges, inputs, outputs, verbose=False)
tables, objectives = [], []
for i in range(100):
    frame, p = li.mt.find_causalnet(g, inputs, outputs, weights,
        node_cutoff=0.1, max_penalty=1, min_penalty=0.1, edge_penalty=0.2,
        verbose=False, seed=i, solver='scipy', scipy_options={'mip_rel_gap':0.0})
    tables.append(frame.assign(seed=i))
    objectives.append([float(np.asarray(obj.value).item()) for obj in p.objectives])
pd.concat(tables, ignore_index=True).to_csv('direct.tsv', sep=chr(9), index=False)
Path('direct.json').write_text(json.dumps(objectives))
"""


def run(a, root):
    env = dict(os.environ, PYTHONHASHSEED='0', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               NUMBA_CACHE_DIR=str(root/'numba'), MPLCONFIGDIR=str(root/'mpl'))
    for var in ('PYTHONPATH', 'PYTHONHOME', 'GRB_LICENSE_FILE'):
        env.pop(var, None)

    def jar(command, dest, rc=0):
        p = subprocess.run([a.java, '-jar', a.jar, *command, '--out', dest, '--no-config', '--no-log'],
                           env=env, cwd=root, timeout=360, capture_output=True)
        check(p.returncode == rc, (p.returncode, p.stderr[-700:]))
        if rc:
            check(set(x.name for x in (root/dest).iterdir()) ==
                  {'analysis-status.json','WARNINGS.md','manifest.yaml'}, 'unexpected output on error')
        return p.stderr.decode(errors='replace')

    (root/'network').write_text('source\tmor\ttarget\nA\t1\tB\nB\t-1\tD\nA\t1\tC\nC\t1\tE\n'
                                'A\t1\tF\nF\t1\tE\nA\t-1\tH\nH\t1\tE\n')
    (root/'inputs').write_text('node\tscore\nA\t1\n')
    (root/'outputs').write_text('node\tscore\nD\t-1\nE\t1\n')

    # Prepare the same weights from sparse entries with 100 target cells and one excluded cell.
    (root/'genes').write_text('node\nB\nC\nF\nH\n')
    (root/'cells').write_text('cell\tcell_type\n' + ''.join(f'c{i}\tTest\n' for i in range(100))
                              + 'excluded\tOther\n')
    entries = [(g, i + 1) for g, count in enumerate([80, 90, 10, 1], 1) for i in range(count)]
    entries.append((4, 101))
    (root/'x.mtx').write_text('%%MatrixMarket matrix coordinate real general\n4 101 182\n'
                              + ''.join(f'{g} {i} {int(i != 1)}\n' for g,i in entries))
    jar(['causal-fit','prepare','--profile','network','--network','network','--inputs','inputs',
         '--outputs','outputs','--expression','x.mtx','--cells','cells','--genes','genes',
         '--target','Test'], 'prior')
    check({r['node']:float(r['weight']) for r in read(root/'prior/weights.tsv')} ==
          {'B':.8,'C':.9,'F':.1,'H':.01}, 'wrong stored entry counts')
    check({r['metric']:r['value'] for r in read(root/'prior/summary.tsv')}['selected_explicit_zeros']=='4',
          'expected four explicit zeros among selected cells')
    cmd = ['causal-fit','run','--network','prior/network.tsv','--inputs','prior/inputs.tsv',
           '--outputs','prior/outputs.tsv','--weights','prior/weights.tsv','--python',a.python,'--solver']
    skip = jar(cmd + ['gurobi'], 'skip', 3)
    check('GRB_LICENSE_FILE' in skip and 'SKIP3' in skip, skip)
    check('HiGHS' in jar(cmd + ['scipy'], 'fit'), 'missing solver warning')
    subprocess.run([a.python, '-s','-P','-B','-X','utf8','-c',REFERENCE], cwd=root, env=env,
                   check=True, timeout=360)
    direct = read(root/'direct.tsv')
    fits = read(root/'fit/fits.tsv')
    check(fits == direct and len(fits) == 900, 'direct edge list differs')
    sums = read(root/'fit/objectives.tsv')
    reference = json.loads((root/'direct.json').read_text())
    check(len(sums) == len(reference) == 100, 'incomplete seed series')
    signals = read(root/'fit/signal-checks.tsv')
    check(len(signals) == 100, 'incomplete edge perturbation checks')
    replay = read(root/'fit/objective-checks.tsv')
    check(len(replay) == 100 and not (root/'fit/private').exists(), 'incomplete replay or private files')
    errors = dict.fromkeys(('loss','edge','node','noise','total'), 0.)
    for i,r in enumerate(sums):
        check(int(r['seed']) == i and r['status'] == 'optimal' and r['solver'] == 'SCIPY', 'nonoptimal fit')
        parts = [float(r[k]) for k in ('loss','edge','node','noise')]
        check(parts == reference[i], 'objective differs')
        loss, edge, node, noise = parts
        audit = replay[i]
        check([int(audit[k]) for k in ('seed','active_unmeasured','flows_without_signal','exported_signals')]
              == [i,2,2,9], 'invalid node, flow or signal counts')
        for k in errors:
            diff = abs(float(audit['replayed_' + k]) - float(r[k]))
            check(diff <= 1e-10 + 1e-12 * abs(float(r[k])), f'wrong replay at seed {i} for {k}')
            errors[k] = max(errors[k], diff)
        signal = signals[i]
        check([int(signal[k]) for k in ('seed','unmeasured_nodes','model_edges','exported_signals')]
              == [i,4,15,9], 'unexpected augmented graph or export size')
        check(float(signal['flow_indicators']) == edge, 'flow count differs')
        check(abs(float(signal['replayed_noise']) - noise) < 1e-12 and noise > 0,
              'Java replay differs from the fourth LIANA+ objective')
        check(abs(float(r['total']) - (loss + .2*edge + node + noise)) < 1e-10, 'weighted objective')
    jar(['corneto','graph','--input','fit/fits.tsv','--profile','seeds'], 'graph')
    shown = read(root/'graph/network.tsv')
    check(len(shown) == 6, 'check biological edges and alternating branches')
    counts = {k:sum(r['source']=='A' and r['target']==k for r in fits) for k in ('B','C','F')}
    check(counts['B']==100 and counts['C']+counts['F']==100 and min(counts.values())>0, 'branch allocation')
    for r in shown:
        count = sum(t['source']==r['source'] and t['target']==r['target'] for t in direct)
        check(r['drawn']=='true' and count>0 and float(r['occurrence'])==count/100, 'occurrence differs')
    import runpy
    enumeration = Path(__file__).with_name('exhaustive.py')
    folder = root / 'crossing'
    folder.mkdir()
    crossing = runpy.run_path(str(enumeration))['check_crossing'](a, folder, env)
    result = dict(crossing=crossing, replay_errors=errors, replayed_seeds=len(replay),
                  enumeration_sha256=hashlib.sha256(enumeration.read_bytes()).hexdigest(),
                  jar_sha256=hashlib.sha256(a.jar.read_bytes()).hexdigest(),
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  prepared_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                   for p in (root/'prior').glob('*.tsv')},
                  replayed_perturbations=len(signals), model_edges=15, unmeasured_nodes=4,
                  selected_per_seed=9, flow_counts=sorted({float(r['edge']) for r in sums}),
                  max_signal_error=max(abs(float(r['replayed_noise']) - ref[3]) for r,ref in zip(signals,reference)),
                  direct_rows=len(direct), matched_objective_components=400, optimal=len(sums), solver_confirmed='SCIPY',
                  runtime=read(root/'fit/runtime.tsv'), branches=counts, displayed=len(shown),
                  missing_license_exit=3, gurobi_executed=False, study_data=False)
    with a.out.open('x',encoding='utf8') as f:
        json.dump(result,f,indent=2)
        f.write('\n')
    print(counts)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('java','python','jar','out'):
        ap.add_argument('--'+name, type=Path, required=True)
    args = ap.parse_args()
    args.java, args.python, args.jar = [p.absolute() for p in (args.java,args.python,args.jar)]
    with tempfile.TemporaryDirectory() as folder:
        run(args, Path(folder))
