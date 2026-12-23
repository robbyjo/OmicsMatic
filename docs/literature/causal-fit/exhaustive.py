# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent enumeration of a three-link, four-letter R046 solver fixture."""
import csv
import json
import math
import subprocess


DRAWS = """
import json
import numpy as np
# Observed in CORNETO 0.9.1a5 with CPython 3.11.8 and PYTHONHASHSEED=0.
order = ['AB', 'BC', 'BD']
draws = []
for seed in range(100):
    rng = np.random.default_rng(seed)
    draws.append([rng.uniform(.005, .01), rng.uniform(.01, .02, 10).tolist()])
print(json.dumps([order, draws]))
"""

# Source, target, interaction. The first three positions come from graph pruning.
BASE = {'AB': ('A', 'B', 1), 'BC': ('B', 'C', -1), 'BD': ('B', 'D', 1)}
AUGMENTED = [
    ('_s', '_pert_c0', 1), ('_pert_c0', 'A', 1),
    ('C', '_meas_c0', -1), ('D', '_meas_c0', 1),
    ('_meas_c0', '_t', 1), ('', '_s', 0), ('_t', '', 0)
]


def _solutions(order, jitter, noise):
    """Enumerate every nondominated solution, without LIANA+, CORNETO or CVXPY."""
    # The forced positive measurement dummy requires C or D. Each output has
    # only one path. Positive costs rule out all unneeded links and signals.
    # Inflow activates _s. The two terminal links must carry flow, but their
    # signals have no reward. B is the sole intermediate, exactly at cutoff.
    for branch, c, d in [('C_only', True, False), ('D_only', False, True), ('both', True, True)]:
        selected = {order.index('AB'), 3, 4, 8}
        if c:
            selected.update((order.index('BC'), 5))
        if d:
            selected.update((order.index('BD'), 6))
        loss = (0 if c else 1) + (0 if d else .43)
        edge = len(selected) + 2
        node = .1 + jitter
        perturbation = math.fsum(noise[i] for i in selected)
        total = loss + .2 * edge + node + perturbation
        yield total, branch, sorted(selected), dict(loss=loss, edge=edge, node=node,
                                                     noise=perturbation, total=total)


def _read(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def check_crossing(a, root, env):
    """Check scores, ordered exports and both replay reports for seeds 0..99."""
    _check(env.get('PYTHONHASHSEED') == '0' and 'GRB_LICENSE_FILE' not in env,
           'Use the pinned hash seed and the open-source solver environment')
    tables = {
        'network': 'source\tmor\ttarget\nA\t1\tB\nB\t-1\tC\nB\t1\tD\n',
        'inputs': 'node\tscore\nA\t1\n',
        'outputs': 'node\tscore\nC\t-1\nD\t0.43\n',
        'weights': 'node\tweight\nB\t0.10\n',
    }
    args = [a.java, '-jar', a.jar, 'causal-fit', 'run']
    for name, text in tables.items():
        with (root/name).open('x', encoding='utf8', newline='') as table:
            table.write(text)
        args.extend(['--' + name, name])
    rng = subprocess.run([a.python, '-s', '-P', '-B', '-X', 'utf8', '-c', DRAWS],
                         cwd=root, env=env, check=True, capture_output=True, timeout=60)
    order, draws = json.loads(rng.stdout)
    _check(sorted(order) == sorted(BASE) and len(draws) == 100, 'Invalid reference inputs')
    edges = [BASE[k] for k in order] + AUGMENTED
    run = subprocess.run(args + ['--solver', 'scipy', '--python', a.python,
                                  '--out', 'fit', '--no-config', '--no-log'],
                         cwd=root, env=env, capture_output=True, timeout=360)
    _check(run.returncode == 0, (run.returncode, run.stderr[-700:]))
    dest = root/'fit'
    objectives, replay, checks = [_read(dest/name) for name in
                                  ('objectives.tsv', 'objective-checks.tsv', 'signal-checks.tsv')]
    _check(len(objectives) == len(replay) == len(checks) == 100, 'Expected 100 solved and replayed seeds')
    fits = iter(_read(dest/'fits.tsv'))
    counts = {'C_only': 0, 'D_only': 0, 'both': 0}
    errors = {key: 0.0 for key in ('loss', 'edge', 'node', 'noise', 'total')}
    min_gap = math.inf
    states = {'': 0, '_s': 1, '_pert_c0': 1, 'A': 1, 'B': 1, 'C': -1, 'D': 1, '_meas_c0': 1}
    for seed, (jitter, noise) in enumerate(draws):
        solutions = sorted(_solutions(order, jitter, noise))
        total, branch, selected, expected = solutions[0]
        gap = solutions[1][0] - total
        _check(gap > 1e-6, f'Unresolved numerical tie at seed {seed}')
        min_gap = min(min_gap, gap)
        counts[branch] += 1
        obj, rep, sig = objectives[seed], replay[seed], checks[seed]
        _check(all(row['seed'] == str(seed) for row in (obj, rep, sig)) and
               obj['solver'] == 'SCIPY' and obj['status'] == 'optimal', f'Wrong fit at seed {seed}')
        for key, target in expected.items():
            actual = [obj[key], rep['replayed_' + key]]
            if key == 'edge':
                actual.append(sig['flow_indicators'])
            if key == 'noise':
                actual.append(sig['replayed_noise'])
            for value in actual:
                delta = abs(float(value) - target)
                _check(delta <= 1e-10 + 1e-12 * abs(target), f'Wrong {key} at seed {seed}')
                errors[key] = max(errors[key], delta)
        _check(int(sig['model_edges']) == 10 and int(sig['unmeasured_nodes']) == 1 and
               int(rep['active_unmeasured']) == 1 and int(rep['flows_without_signal']) == 2 and
               int(rep['exported_signals']) == int(sig['exported_signals']) == len(selected),
               f'Unexpected signal or flow counts at seed {seed}')
        for i in selected:
            s, t, sign = edges[i]
            row = next(fits, None)
            _check(row is not None and row['seed'] == str(seed) and
                   (row['source'], row['target']) == (s, t), f'Wrong edge at seed {seed}, index {i}')
            values = {'edge_type': sign, 'edge_pred_val': 1 if i == 8 else sign * states[s],
                      'source_pred_val': states[s], 'target_pred_val': states[t]}
            for key, target in values.items():
                _check(abs(float(row[key]) - target) <= 1e-10, f'Wrong {key} at seed {seed}, index {i}')
    _check(next(fits, None) is None, 'Trailing fitted rows')
    _check(counts['C_only'] and counts['both'] and not counts['D_only'], 'Missing crossing')
    return dict(seeds=len(draws), branches=counts, nonzero_loss_seeds=counts['C_only'],
                prior_order=order, flows_without_signal_per_seed=2, min_gap=min_gap, max_errors=errors)
