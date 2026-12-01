"""Export an already fitted sklearn forest for the native tree-path-dependent operation.

Call export_model(model, feature_names, output_path) in your own Python session.
This module never downloads, installs, trains or deserializes a model.
"""
import json
from pathlib import Path


def export_model(model, feature_names, output_path):
    import numpy as np
    import shap
    import sklearn
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
    if shap.__version__ != '0.42.1' or sklearn.__version__ not in ('1.2.2', '1.3.0'):
        raise ValueError('Use explicit SHAP0.42.1 with sklearn1.2.2 or1.3.0; another version is not inferred.')
    if not isinstance(model, (RandomForestClassifier, RandomForestRegressor)):
        raise ValueError('This exporter is qualified for fitted sklearn random forests only.')
    names = list(feature_names)
    if not all(isinstance(name, str) for name in names) or len(names) != model.n_features_in_:
        raise ValueError('Retain every literal model feature name in original column order.')
    if hasattr(model, 'feature_names_in_') and names != list(model.feature_names_in_):
        raise ValueError('Fitted feature names/order differ; no reordering or renaming.')
    explainer = shap.TreeExplainer(model, data=None, feature_perturbation='tree_path_dependent', model_output='raw')
    tree_model = explainer.model
    if isinstance(model, RandomForestClassifier):
        outputs = ['class[' + str(i) + ']=' + json.dumps(value.item() if isinstance(value, np.generic) else value,
                                                       ensure_ascii=False, allow_nan=False)
                   for i, value in enumerate(model.classes_)]
    else:
        outputs = ['output[' + str(i) + ']' for i in range(tree_model.num_outputs)]
    if len(outputs) != tree_model.num_outputs:
        raise ValueError('Complete model output population is unsupported; no output is dropped.')
    document = dict(schema_version=1, format='SHAP_0.42.1_PREPARED_TREES',
                    input_precision='float32' if tree_model.input_dtype == np.float32 else 'float64',
                    source_model_label=type(model).__name__ + ';sklearn=' + sklearn.__version__ + ';SHAP=0.42.1;training-covers',
                    feature_names=names, output_names=outputs,
                    base_offset=np.asarray(tree_model.base_offset).reshape(-1).tolist(),
                    trees=[dict(children_left=t.children_left.tolist(), children_right=t.children_right.tolist(),
                                children_default=t.children_default.tolist(), features=t.features.tolist(),
                                thresholds=t.thresholds.tolist(), node_sample_weight=t.node_sample_weight.tolist(),
                                values=t.values.tolist()) for t in tree_model.trees])
    target = Path(output_path)
    with target.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(document, stream, ensure_ascii=False, allow_nan=False)
        stream.write('\n')
    return document


if __name__ == '__main__':
    print(__doc__)
