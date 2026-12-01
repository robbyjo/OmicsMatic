"""Original pinned genomic DeepExplainer plus complete source outputs.

No downloads, installation, model fitting, data filtering or network access.
Hypothetical combination follows the MIT-licensed genomic notebook in the
original AvantiShri/shap repository; its notice is packaged with this source.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import traceback


class Unavailable(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with open(str(path), encoding='utf8') as stream:
        return json.load(stream)


def write(path, value):
    with open(str(path), 'x', encoding='utf8', newline='\n') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def file_pin(path):
    digest = hashlib.sha256()
    with open(str(path), 'rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''):
            digest.update(chunk)
    return dict(bytes=Path(path).stat().st_size, sha256=digest.hexdigest())


def environment(fork_root):
    version = platform.python_version()
    if (platform.system(), version) not in [('Windows', '3.7.9'), ('Linux', '3.7.17')]:
        raise Unavailable('Explicit original-runtime profiles require Windows Python3.7.9 or Linux Python3.7.17')
    fork_root = Path(fork_root).resolve()
    lock = read(Path(__file__).with_name('fork-source-lock.json'))
    actual = {p.relative_to(fork_root).as_posix() for p in fork_root.rglob('*.py')}
    expected = {row['path'] for row in lock['files'] if row['path'].endswith('.py')}
    require(actual == expected, 'Complete original fork Python source population differs')
    for row in lock['files']:
        require(file_pin(fork_root / row['path']) == {k: row[k] for k in ('bytes', 'sha256')}, 'Original fork source differs: ' + row['path'])
    sys.path.insert(0, str(fork_root))
    try:
        import pkg_resources
        import numpy as np
        import tensorflow as tf
        import keras
        import shap
        import deeplift.dinuc_shuffle as shuffle_module
    except ImportError as error:
        raise Unavailable('Missing exact permitted dependency; install the separate pinned environment: ' + str(error))
    require(Path(shap.__file__).resolve() == fork_root / 'shap/__init__.py', 'Another SHAP provider shadowed the original genomic fork')
    versions = {}
    for line in Path(__file__).with_name('reference-requirements.txt').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        requirement = next(pkg_resources.parse_requirements(line))
        if requirement.marker and not requirement.marker.evaluate():
            continue
        try:
            distribution = pkg_resources.get_distribution(requirement.project_name)
        except pkg_resources.DistributionNotFound:
            raise Unavailable('Required exact dependency is missing: ' + str(requirement))
        if distribution not in requirement:
            raise Unavailable('Required exact dependency differs: ' + str(requirement) + '; actual=' + distribution.version)
        versions[requirement.key] = distribution.version
    require((np.__version__, tf.__version__, keras.__version__, shap.__version__) == ('1.16.6', '1.14.0', '2.2.4', '0.29.3'), 'Loaded original dependency identities differ')
    require(file_pin(shuffle_module.__file__)['sha256'] == 'd3cd8c094d2e91fabcb99ac22f700b828003e8cdba0cf47c8df07fcb799a8023', 'Original deeplift0.6.13.0 dinucleotide code differs')
    return (np, tf, shap, shuffle_module.dinuc_shuffle), dict(
        status='PINNED_ORIGINAL_GENOMIC_DEEP_SHAP_RUNTIME', python_version=version,
        system=platform.system(), executable=str(Path(sys.executable).resolve()), prefix=str(Path(sys.prefix).resolve()),
        base_prefix=str(Path(sys.base_prefix).resolve()), fork_root=str(fork_root), fork_commit=lock['commit'],
        fork_version='0.29.3', expected_distributions=versions, source_patched=False,
        requested_operation='TensorFlow DeepExplainer; original optional tree C extension is not required',
        deeplift_dinuc_source=file_pin(shuffle_module.__file__), biological_validation=False, author_environment_reproduced=False)


def safe_architecture(document):
    allowed = {'Model', 'Sequential', 'InputLayer', 'Conv1D', 'Activation', 'BatchNormalization', 'Dropout',
               'MaxPooling1D', 'AveragePooling1D', 'GlobalMaxPooling1D', 'GlobalAveragePooling1D', 'Flatten',
               'Dense', 'Reshape', 'Permute', 'Add', 'Multiply', 'Concatenate', 'ZeroPadding1D', 'Cropping1D',
               'VarianceScaling', 'RandomNormal', 'RandomUniform', 'TruncatedNormal', 'Zeros', 'Ones', 'Constant',
               'Identity', 'Orthogonal', 'GlorotUniform', 'GlorotNormal', 'glorot_uniform', 'glorot_normal', 'he_uniform', 'he_normal',
               'lecun_uniform', 'lecun_normal', 'L1L2', 'l1_l2', 'l1', 'l2', 'MaxNorm', 'NonNeg', 'UnitNorm', 'MinMaxNorm'}
    def visit(value):
        if isinstance(value, dict):
            if 'class_name' in value and value['class_name'] not in allowed:
                raise Unavailable('Unsupported custom/serialized model class; no execution or substitute: ' + str(value['class_name']))
            for child in value.values():
                visit(child)
        elif isinstance(value, list):
            for child in value:
                visit(child)
    require(document.get('class_name') in ('Model', 'Sequential'), 'A complete original Keras model JSON is required')
    visit(document)


def hypothetical(np, multipliers, original, backgrounds):
    # Same operation order as the licensed original genomic notebook callback.
    projected = np.zeros_like(backgrounds[0]).astype('float')
    require(len(original) == len(multipliers) == len(backgrounds) == 1 and original[0].ndim == 2, 'One complete genomic input mode required')
    for base in range(original[0].shape[-1]):
        alternate = np.zeros_like(original[0]).astype('float')
        alternate[:, base] = 1.0
        difference = alternate[None, :, :] - backgrounds[0]
        projected[:, :, base] = np.sum(difference * multipliers[0], axis=-1)
    return [np.mean(projected, axis=0)]


def run(request, modules, runtime):
    np, tf, shap, dinuc_shuffle = modules
    rows, length, outputs = request['rows'], request['sequence_length'], len(request['output_names'])
    require(rows > 0 and length > 0 and outputs > 0 and request['reference_count'] == 100, 'Complete genomic dimensions and100 references required')
    tokens = np.fromfile(request['tokens'], dtype=np.uint8)
    refs = np.fromfile(request['references'], dtype=np.uint8)
    require(tokens.size == rows * length and refs.size == rows * 100 * length, 'Complete original/native token population differs')
    tokens = tokens.reshape(rows, length); refs = refs.reshape(rows, 100, length)
    require(np.all(tokens <= 4) and np.all(refs <= 4), 'Invalid original ACGTN token')
    alphabet = np.identity(5, dtype=np.float32)[:, :4]
    x = alphabet[tokens]
    # Compare every Java-generated reference with original repeated single calls.
    for row in range(rows):
        rng = np.random.RandomState(request['seed'])
        for replicate in range(100):
            original = dinuc_shuffle(x[row], rng=rng)
            require(np.array_equal(original, alphabet[refs[row, replicate]]), 'Native/original complete dinucleotide reference differs')
    # Inspect all self-contained weights before starting any model attribution.
    import h5py
    model_values = 0
    for model_info in request['models']:
        safe_architecture(read(model_info['architecture']))
        with h5py.File(model_info['weights'], 'r') as weights:
            visited = set()
            pending = [weights]
            while pending:
                group = pending.pop()
                address = h5py.h5o.get_info(group.id).addr
                if address in visited:
                    continue
                visited.add(address)
                require(len(visited) <= 1000000, 'Complete HDF5 object population exceeds supported inspection capacity')
                for name in group:
                    if not isinstance(group.get(name, getlink=True), h5py.HardLink):
                        raise Unavailable('Weights must be self-contained; external/soft HDF5 links are outside this source profile')
                    node = group[name]
                    if isinstance(node, h5py.Group):
                        pending.append(node)
                    else:
                        if node.dtype.kind not in 'biuf':
                            raise Unavailable('Unsupported non-real weight dataset; no dtype repair or imaginary-value discard')
                        model_values += node.size
                        require(model_values <= request['maximum_model_values'], 'Complete model-value capacity exceeded; no weights omitted')
    results = []
    for index, model_info in enumerate(request['models']):
        document = read(model_info['architecture']); safe_architecture(document)
        tf.keras.backend.clear_session(); tf.reset_default_graph()
        session = tf.Session(config=tf.ConfigProto(intra_op_parallelism_threads=1, inter_op_parallelism_threads=1, device_count={'GPU': 0}))
        tf.keras.backend.set_session(session)
        # Select inference before loading the original JSON; no training step occurs.
        tf.keras.backend.set_learning_phase(0)
        try:
            with tf.device('/CPU:0'):
                model = tf.keras.models.model_from_json(json.dumps(document))
                model.load_weights(model_info['weights'])
            require(all(np.isfinite(value).all() for value in model.get_weights()), 'Original model weights contain nonfinite values; no repair')
            if len(model.inputs) != 1 or len(model.outputs) != 1:
                raise Unavailable('One original sequence input and one complete vector output tensor required')
            require(model.input_shape == (None, length, 4) and model.output_shape == (None, outputs), 'Complete model/input/output dimensions differ; no axis or class dropped')
            if (model.inputs[0].dtype != tf.float32 or model.outputs[0].dtype != tf.float32
                    or any(value.dtype.base_dtype != tf.float32 for value in model.weights)):
                raise Unavailable('The explicit genomic source profile requires original float32 input, model weights and final output; no mixed-precision substitution')
            cursor = [0]
            def background(original_modes):
                row = cursor[0] % rows
                require(len(original_modes) == 1 and np.array_equal(original_modes[0], x[row]), 'Original callback sequence order differs')
                cursor[0] += 1
                return [alphabet[refs[row]]]
            explainer = shap.DeepExplainer((model.inputs[0], model.outputs[0]), background, session=session,
                combine_mult_and_diffref=lambda mult, orig_inp, bg_data: hypothetical(np, mult, orig_inp, bg_data))
            from shap.explainers.deep.deep_tf import op_handlers
            unknown = set(explainer.explainer.used_types) - set(op_handlers)
            if unknown:
                raise Unavailable('Original deep rule set does not cover these input-dependent graph operators: ' + ','.join(sorted(unknown)))
            values = np.asarray(explainer.shap_values(x))
            require(values.shape == (outputs, rows, length, 4) and cursor[0] == rows * outputs, 'Every original output/row/base and reference callback must complete')
            predictions = session.run(model.outputs[0], {model.inputs[0]: x})
            baseline = np.asarray([session.run(model.outputs[0], {model.inputs[0]: alphabet[refs[row]]}).mean(axis=0) for row in range(rows)])
            require(np.isfinite(values).all() and np.isfinite(predictions).all() and np.isfinite(baseline).all(), 'Original Deep SHAP contains nonfinite scores/predictions; no repair')
            prefix = Path(request['source_out']) / ('model-' + str(index))
            files = {}
            for name, array in [('hypothetical', values), ('predictions', predictions), ('background-mean', baseline)]:
                path = str(prefix) + '-' + name + '.f64le'
                require(not Path(path).exists(), 'Original source output exists')
                np.asarray(array, dtype='<f8').tofile(path)
                files[name] = dict(name=Path(path).name, shape=list(array.shape), pin=file_pin(path))
            results.append(dict(index=index, label=model_info['label'], files=files, reference_callbacks=cursor[0],
                                graph_operators=sorted(explainer.explainer.used_types), inference_phase=True,
                                input_dtype=model.inputs[0].dtype.name, output_dtype=model.outputs[0].dtype.name,
                                session_devices=[dict(name=device.name, device_type=device.device_type) for device in session.list_devices()]))
        finally:
            session.close()
    write(Path(request['source_out']) / 'SOURCE-COMPLETED.json', dict(
        status='COMPLETE_ORIGINAL_GENOMIC_DEEP_SHAP', runtime=runtime, rows=rows, sequence_length=length,
        output_names=request['output_names'], reference_count=100, seed=request['seed'],
        native_references_compared_to_original=True, all_models=results,
        baseline_scope='Per-observation100-reference prediction mean in original float32 reduction; callable original explainer has no global expected_value',
        source_patched=False, model_trained=False, source_outputs_modified=False, author_recipe_reproduced=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['probe', 'run'])
    parser.add_argument('request', type=Path)
    args = parser.parse_args()
    request = read(args.request)
    try:
        modules, runtime = environment(request['fork_root'])
        if args.mode == 'probe':
            write(request['out'], runtime)
        else:
            run(request, modules, runtime)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        failure = dict(status='SKIP3' if code == 3 else 'FAIL2', error=str(error),
            required_action='Read original stderr. Supply the exact permitted runtime/model and complete inputs. No completed prefix is admitted; diagnose and retry NEW paths. Do not substitute an attribution method, model, class, background or repaired value.')
        print(json.dumps(failure), file=sys.stderr)
        if args.mode == 'run' and not (Path(request['source_out']) / 'SOURCE-FAILURE.json').exists():
            write(Path(request['source_out']) / 'SOURCE-FAILURE.json', failure)
        traceback.print_exc()
        sys.exit(code)
