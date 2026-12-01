"""Complete prepared-tree references from original SHAP, plus an independent coalition oracle.

No downloads, installation, model deserialization or study data are used here.
The forest fits below are deterministic synthetic software controls.
"""
import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import warnings

import numpy as np
import shap
import sklearn
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor


def encoded(value):
    if isinstance(value, np.ndarray):
        return encoded(value.tolist())
    if isinstance(value, (np.integer, np.floating)):
        return encoded(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return 'NaN' if math.isnan(value) else 'Infinity' if value > 0 else '-Infinity'
    if isinstance(value, dict):
        return {k: encoded(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encoded(v) for v in value]
    return value


def write(path, value):
    path.write_text(json.dumps(encoded(value), indent=2, allow_nan=False) + '\n', encoding='utf8', newline='\n')


def model_document(explainer):
    model = explainer.model
    return dict(schema_version=1, format='SHAP_0.42.1_PREPARED_TREES',
                input_precision='float32' if model.input_dtype == np.float32 else 'float64',
                source_model_label=model.original_model.__class__.__name__ if hasattr(model, 'original_model') else 'prepared original SHAP ensemble',
                feature_names=[],
                output_names=[f'output_{i}' for i in range(model.num_outputs)],
                base_offset=np.asarray(model.base_offset).reshape(-1),
                trees=[dict(children_left=t.children_left, children_right=t.children_right,
                            children_default=t.children_default, features=t.features, thresholds=t.thresholds,
                            node_sample_weight=t.node_sample_weight, values=t.values) for t in model.trees])


def coalition_values(model, row, features):
    """Direct conditional-tree traversal, without the Tree SHAP path recurrences."""
    row = np.asarray(row, dtype=model.input_dtype)
    def tree_value(tree, node, selected):
        left, right = int(tree.children_left[node]), int(tree.children_right[node])
        if left == -1:
            return tree.values[node].copy()
        feature = int(tree.features[node])
        if feature in selected:
            child = int(tree.children_default[node]) if np.isnan(row[feature]) else left if row[feature] <= tree.thresholds[node] else right
            return tree_value(tree, child, selected)
        return (tree.node_sample_weight[left] * tree_value(tree, left, selected)
                + tree.node_sample_weight[right] * tree_value(tree, right, selected)) / tree.node_sample_weight[node]
    result = {}
    for mask in range(1 << features):
        selected = {i for i in range(features) if mask & (1 << i)}
        total = np.asarray(model.base_offset).reshape(-1).copy()
        for tree in model.trees:
            total += tree_value(tree, 0, selected)
        result[mask] = total
    phi = np.zeros((features, model.num_outputs))
    for feature in range(features):
        for mask, value in result.items():
            if mask & (1 << feature):
                continue
            size = mask.bit_count()
            weight = math.factorial(size) * math.factorial(features - size - 1) / math.factorial(features)
            phi[feature] += weight * (result[mask | (1 << feature)] - value)
    return phi


def fixture(output):
    assert shap.__version__ == '0.42.1' and sklearn.__version__ in ('1.2.2', '1.3.0') and np.__version__ == '1.24.4'
    output.mkdir(parents=True, exist_ok=False)
    exporter_path = Path(__file__).resolve().parents[3] / 'src/main/resources/org/jlinalg/omics/shap0421/export_prepared_tree.py'
    specification = importlib.util.spec_from_file_location('omicsmatic_shap_exporter', exporter_path)
    exporter = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(exporter)
    rng = np.random.RandomState(94173)
    cases = []
    def add(name, model, training, target, observations, sample_weight=None, independent=True):
        model.fit(training, target, sample_weight=sample_weight)
        explainer = shap.TreeExplainer(model, feature_perturbation='tree_path_dependent', model_output='raw')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            raw = explainer.shap_values(observations, check_additivity=True)
            values = np.stack(raw, axis=-1) if isinstance(raw, list) else np.asarray(raw)[..., None]
            predictions = np.asarray(explainer.model.predict(observations)).reshape(len(observations), -1)
        baseline = np.asarray(explainer.expected_value).reshape(-1)
        assert np.allclose(baseline + values.sum(axis=1), predictions, rtol=1e-11, atol=1e-11)
        if independent:
            assert observations.shape[1] <= 8
            # Every observation and coalition, including unused/repeated split features.
            with np.errstate(over='ignore'):
                oracle = np.stack([coalition_values(explainer.model, row, observations.shape[1]) for row in observations])
            assert np.allclose(values, oracle, rtol=2e-11, atol=2e-11), name
        directory = output / name
        directory.mkdir()
        document = model_document(explainer)
        document['feature_names'] = [f'feature_{i}' for i in range(observations.shape[1])]
        exported = exporter.export_model(model, document['feature_names'], directory / 'model.json')
        for key in ['schema_version', 'format', 'input_precision', 'feature_names', 'base_offset', 'trees']:
            assert encoded(document[key]) == exported[key], (name, key)
        write(directory / 'observations.json', dict(schema_version=1, feature_names=document['feature_names'],
                                                   row_ids=[f'row_{i}' for i in range(len(observations))], values=observations))
        write(directory / 'expected.json', dict(expected_value=baseline, predictions=predictions, values=values,
                                               mean_absolute_values=np.mean(np.abs(values), axis=0),
                                               original_warnings=[str(w.message) for w in caught],
                                               independent_all_coalitions_checked=independent))
        cases.append(dict(name=name, rows=len(observations), features=observations.shape[1], outputs=values.shape[-1],
                          trees=len(explainer.model.trees), nodes=sum(len(t.children_left) for t in explainer.model.trees),
                          depth=explainer.model.max_depth, independent_all_coalitions_checked=independent))
    x = rng.normal(size=(97, 5))
    add('weighted-binary', RandomForestClassifier(n_estimators=9, max_depth=5, random_state=31, n_jobs=1),
        x, (x[:, 0] * x[:, 1] + x[:, 2] > .1).astype(int), x, sample_weight=rng.uniform(.1, 3, len(x)))
    x = rng.normal(size=(71, 4))
    add('multiclass', RandomForestClassifier(n_estimators=7, max_depth=5, random_state=74, n_jobs=1),
        x, np.argmax(np.column_stack([x[:, 0], x[:, 1], -x[:, 0] - x[:, 1]]), axis=1), x)
    x = rng.normal(size=(59, 4))
    add('multioutput-regression', RandomForestRegressor(n_estimators=7, max_depth=5, random_state=72, n_jobs=1),
        x, np.column_stack([x[:, 0] ** 2 + x[:, 2], x[:, 0] * x[:, 1] - x[:, 3]]), x)
    x = np.linspace(-2, 2, 65).reshape(-1, 1)
    add('repeated-feature', RandomForestRegressor(n_estimators=3, max_depth=9, bootstrap=False, random_state=29, n_jobs=1),
        x, np.sin(x[:, 0] * 7), x)
    x = rng.normal(size=(19, 3))
    add('stumps', RandomForestRegressor(n_estimators=3, random_state=7, n_jobs=1), x, np.full(len(x), 2.75), x)
    x = np.array([[0.], [1.]])
    observations = np.array([[0.5], [np.nextafter(np.float32(.5), np.float32(np.inf))],
                             [np.nextafter(.5, np.inf)], [-0.0], [np.nan], [np.inf], [-np.inf], [1e300]])
    add('literal-threshold-missing-and-infinity', RandomForestClassifier(n_estimators=1, bootstrap=False, random_state=4, n_jobs=1), x, [0, 1], observations)
    x = rng.lognormal(size=(342, 37))
    x[:, -1] = 1
    y = (np.log(x[:, 0]) + np.log(x[:, 1]) * np.log(x[:, 2]) > 0).astype(int)
    add('whole-large-forest', RandomForestClassifier(n_estimators=31, max_depth=8, random_state=49, n_jobs=1), x, y, x, independent=False)
    from shap import _cext
    kernel = Path(_cext.__file__)
    source = Path(shap.__file__).parent / 'explainers/_tree.py'
    write(output / 'SOURCE.json', dict(status='COMPLETE_SYNTHETIC_ORIGINAL_SHAP0421_REFERENCES',
                                      shap_version=shap.__version__, sklearn_version=sklearn.__version__, numpy_version=np.__version__,
                                      c_extension=dict(name=kernel.name, sha256=hashlib.sha256(kernel.read_bytes()).hexdigest()),
                                      original_tree_source=dict(bytes=source.stat().st_size, sha256=hashlib.sha256(source.read_bytes()).hexdigest()),
                                      prepared_model_exporter_sha256=hashlib.sha256(exporter_path.read_bytes()).hexdigest(),
                                      complete_exported_trees_compared=True,
                                      cases=cases, biological_dataset=False, author_recipe_reproduced=False))
    print(json.dumps(dict(status='PASS_COMPLETE_ORIGINAL_AND_INDEPENDENT_TREE_REFERENCES', cases=len(cases),
                         rows=sum(c['rows'] for c in cases), values=sum(c['rows']*c['features']*c['outputs'] for c in cases))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    fixture(args.out.resolve())
