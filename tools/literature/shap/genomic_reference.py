"""Complete native genomic controls from unchanged licensed upstream NumPy functions."""
import argparse
import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import platform

import numpy as np


def pin(path):
    raw = path.read_bytes()
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def generate(dinuc_source, notebook, output):
    assert np.__version__ == '1.16.6' and platform.python_version().startswith('3.7.')
    assert pin(dinuc_source)['sha256'] == 'd3cd8c094d2e91fabcb99ac22f700b828003e8cdba0cf47c8df07fcb799a8023'
    specification = importlib.util.spec_from_file_location('original_dinuc', str(dinuc_source))
    module = importlib.util.module_from_spec(specification); specification.loader.exec_module(module)
    cells = json.loads(notebook.read_bytes())['cells']
    cell = next(''.join(c['source']) for c in cells if 'def combine_mult_and_diffref(' in ''.join(c.get('source', [])))
    tail = cell[cell.index('def combine_mult_and_diffref('):]
    parsed = ast.parse(tail)
    function = ''.join(tail.splitlines(keepends=True)[:parsed.body[1].lineno - 1]) if len(parsed.body) > 1 else tail
    scope = {'np': np}; exec(compile(ast.Module(body=[parsed.body[0]]), '<original licensed genomic callback>', 'exec'), scope)
    combine = scope['combine_mult_and_diffref']
    alphabet = np.identity(5, dtype=np.float32)[:, :4]
    letters = np.array(list('ACGTN'))
    rng = np.random.RandomState(7719)
    specs = [('single-A', 'A', 1234), ('single-N', 'N', 1234), ('two-tokens', 'AC', 1234),
             ('unique-terminal-N', 'ACN', 1234), ('unknown-token', 'ACGTNACGTN', 1234)]
    specs += [('seed-' + str(seed), 'ACGTTGCAACGTTGCA', seed) for seed in [0, 1234, 4294967295]]
    specs += [('complete-1001-ACGTN', ''.join(letters[rng.randint(0, 5, 1001)]), 1234),
              ('complete-1001-homopolymer', 'A' * 1001, 1234),
              ('complete-1001-terminal-N', 'ACGT' * 250 + 'N', 1234),
              ('complete-1001-ACGT', ''.join(letters[rng.randint(0, 4, 1001)]), 1234)]
    references = []
    for name, sequence, seed in specs:
        tokens = np.array(['ACGTN'.index(c) for c in sequence]); original = alphabet[tokens]
        stream = np.random.RandomState(seed)
        rows = [module.dinuc_shuffle(original, rng=stream) for _ in range(100)]
        strings = [''.join(letters[module.one_hot_to_tokens(row)]) for row in rows]
        references.append(dict(name=name, sequence=sequence, seed=seed, count=100, references=strings))
    original = alphabet[np.array([0, 1, 2, 3, 4, 0, 2, 1, 3, 0, 0, 3, 2, 1, 4, 2, 0])]
    stream = np.random.RandomState(1234)
    backgrounds = np.array([module.dinuc_shuffle(original, rng=stream) for _ in range(100)])
    multipliers = ((np.arange(backgrounds.size).reshape(backgrounds.shape) * 13 % 37 - 18) / 8).astype(np.float32)
    expected = combine([multipliers], [original], [backgrounds])[0]
    observed = expected * original
    means = []
    for count in [6, 10]:
        hypotheses = [expected * ((i + 1) / 4) + ((i % 3) - 1) / 8 for i in range(count)]
        contributions = [value * original for value in hypotheses]
        means.append(dict(models=count, hypotheses=[v.tolist() for v in hypotheses],
                          expected_hypothetical=np.mean(hypotheses, axis=0).tolist(),
                          expected_contributions=np.mean(contributions, axis=0).tolist()))
    value = dict(schema_version=1, status='COMPLETE_ORIGINAL_NUMPY_GENOMIC_CONTROLS',
        python_version=platform.python_version(), numpy_version=np.__version__,
        source_files=dict(dinuc=pin(dinuc_source), original_genomic_notebook=pin(notebook), generator=pin(Path(__file__))),
        original_callback_sha256=hashlib.sha256(function.encode()).hexdigest(),
        reference_cases=references,
        hypothetical_case=dict(sequence=''.join(letters[module.one_hot_to_tokens(original)]),
            references=[list(map(int, module.one_hot_to_tokens(row))) for row in backgrounds],
            multipliers=multipliers.tolist(), expected_hypothetical=expected.tolist(),
            expected_contributions_hex=[[v.hex() for v in row] for row in observed], model_means=means),
        all_references_retained=True, biological_dataset=False, neural_network_qualified=False,
        original_dinuc_source_patched=False, original_callback_body_modified=False)
    with output.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(value, stream, indent=2, allow_nan=False); stream.write('\n')
    print(json.dumps(dict(status=value['status'], complete_reference_cases=len(references),
                         complete_reference_sequences=sum(c['count'] for c in references), output=pin(output))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dinuc-source', type=Path, required=True); parser.add_argument('--notebook', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True); args = parser.parse_args()
    generate(args.dinuc_source, args.notebook, args.out)
