"""Compare every native result value with complete original SHAP reference arrays."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

MAIN = 'org.jlinalg.cli.TreeShapToolsCli'
CAPACITIES = dict(maximum_json_bytes=134217728, maximum_rows=100000, maximum_features=10000,
                  maximum_outputs=100, maximum_trees=10000, maximum_depth=512,
                  maximum_nodes=10000000, maximum_result_values=100000000,
                  maximum_node_visits=100000000000)


def compare(expected, actual, name):
    if isinstance(expected, list):
        assert isinstance(actual, list) and len(expected) == len(actual), name
        return sum(compare(x, y, f'{name}/{i}') for i, (x, y) in enumerate(zip(expected, actual)))
    assert isinstance(expected, (int, float)) and isinstance(actual, (int, float)), name
    assert math.isfinite(expected) and math.isfinite(actual), name
    assert math.isclose(expected, actual, rel_tol=2e-11, abs_tol=2e-11), (name, expected, actual)
    return 1


def run(java, classpath, fixture, output):
    output.mkdir(parents=True, exist_ok=False)
    source = json.loads((fixture / 'SOURCE.json').read_text())
    cases = []
    for case in source['cases']:
        name = case['name']
        inputs = fixture / name
        request = output / (name + '.json')
        request.write_text(json.dumps(dict(schema_version=1, operation='NATIVE_TREE_PATH_DEPENDENT',
                                           model=str(inputs / 'model.json'), observations=str(inputs / 'observations.json'),
                                           capacities=CAPACITIES)), encoding='utf8')
        destination = output / name
        command = [str(java), '-Xmx1g', '-cp', classpath, MAIN]
        result = subprocess.run(command + ['--request', str(request), '--out', str(destination)], capture_output=True, text=True, timeout=300)
        (output / (name + '.stdout.txt')).write_text(result.stdout, encoding='utf8')
        (output / (name + '.stderr.txt')).write_text(result.stderr, encoding='utf8')
        assert result.returncode == 0, (name, result.returncode, result.stderr)
        assert (destination / 'COMPLETED.json').is_file()
        actual = json.loads((destination / 'attributions.json').read_text())
        expected = json.loads((inputs / 'expected.json').read_text())
        count = sum(compare(expected[key], actual[key], key) for key in
                    ['expected_value', 'predictions', 'values', 'mean_absolute_values'])
        observations = json.loads((inputs / 'observations.json').read_text())
        assert actual['row_ids'] == observations['row_ids'] and actual['feature_names'] == observations['feature_names']
        if name == 'literal-threshold-missing-and-infinity':
            assert actual['missing_input_cells'] == 1 and actual['infinite_input_cells'] == 2 and actual['float32_overflow_cells'] == 1
        verified = subprocess.run(command + ['--verify', str(destination)], capture_output=True, text=True, timeout=300)
        assert verified.returncode == 0, (name, verified.stderr)
        cases.append(dict(name=name, complete_rows=case['rows'], compared_values=count,
                          node_visits=actual['node_visits'], saved_replay='PASS'))
    summary = dict(status='PASS_COMPLETE_ORIGINAL_SHAP0421_NATIVE_TREE_PATH_COMPARISONS', cases=cases,
                   rows=sum(c['complete_rows'] for c in cases), compared_values=sum(c['compared_values'] for c in cases),
                   source_fixture_sha256=hashlib.sha256((fixture / 'SOURCE.json').read_bytes()).hexdigest(),
                   relative_tolerance=2e-11, absolute_tolerance=2e-11,
                   interventional_qualified=False, deep_explainer_qualified=False, author_recipe_reproduced=False)
    (output / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8', newline='\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', type=Path, required=True)
    parser.add_argument('--classpath', required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.java.resolve(strict=True), args.classpath, args.fixture.resolve(strict=True), args.out.resolve())
