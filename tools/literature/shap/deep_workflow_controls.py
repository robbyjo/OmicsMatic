"""Complete synthetic neural controls against direct original genomic DeepExplainer calls."""
import argparse
import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys


MAIN = 'org.jlinalg.cli.DeepShapToolsCli'
CAPS = dict(maximum_input_bytes=1073741824, maximum_rows=100000, maximum_sequence_length=1000000,
            maximum_models=100, maximum_outputs=1000, maximum_reference_cells=1000000000,
            maximum_result_values=1000000000, maximum_model_values=100000000,
            maximum_member_bytes=536870912, maximum_capture_bytes=2147483648,
            maximum_files=20000, timeout_seconds=600)


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(value, stream, indent=2, allow_nan=False); stream.write('\n')


def pin(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''): digest.update(chunk)
    return dict(bytes=path.stat().st_size, sha256=digest.hexdigest())


def invoke(java, jar, arguments, log):
    result = subprocess.run([str(java), '-Xmx1g', '-cp', str(jar), MAIN] + list(map(str, arguments)),
                            capture_output=True, timeout=1800)
    log.with_suffix('.stdout.txt').write_bytes(result.stdout); log.with_suffix('.stderr.txt').write_bytes(result.stderr)
    assert result.returncode == 0, (arguments, result.returncode, result.stderr.decode(errors='replace')[-4000:])
    return result


def make_model(tf, np, length, outputs, index, nonlinear):
    tf.keras.backend.clear_session(); tf.reset_default_graph()
    tf.keras.backend.set_session(tf.Session(config=tf.ConfigProto(intra_op_parallelism_threads=1, inter_op_parallelism_threads=1, device_count={'GPU': 0})))
    tf.keras.backend.set_learning_phase(0)
    with tf.device('/CPU:0'):
        x = tf.keras.layers.Input(shape=(length, 4), dtype='float32')
        if nonlinear:
            y = tf.keras.layers.Conv1D(4, 7, activation='relu')(x)
            y = tf.keras.layers.BatchNormalization(fused=False)(y)
            y = tf.keras.layers.MaxPooling1D(3)(y)
            y = tf.keras.layers.Dropout(0.15)(y)
            y = tf.keras.layers.Conv1D(3, 5, activation='tanh')(y)
            y = tf.keras.layers.GlobalAveragePooling1D()(y)
        else:
            y = tf.keras.layers.Flatten()(x)
        y = tf.keras.layers.Dense(outputs, activation='linear')(y)
        model = tf.keras.models.Model(x, y)
        weights = []
        for position, variable in enumerate(model.weights):
            shape = tuple(int(v) for v in variable.shape)
            value = (np.cos(np.arange(np.prod(shape)).reshape(shape) + index * 7 + position) / 9).astype(np.float32)
            if 'moving_variance' in variable.name or 'gamma' in variable.name: value = np.abs(value) + 1
            weights.append(value)
        model.set_weights(weights)
    return model


def controls(args):
    output = args.out.resolve(); output.mkdir(exist_ok=False)
    for key, value in dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='-1',
                           PYTHONDONTWRITEBYTECODE='1', KERAS_BACKEND='tensorflow', MPLCONFIGDIR=str(output/'matplotlib'),
                           KERAS_HOME=str(output/'keras'), IPYTHONDIR=str(output/'ipython')).items(): os.environ[key] = value
    root = Path(__file__).resolve().parents[3]
    worker_path = root/'src/main/resources/org/jlinalg/omics/deepshap/workflow.py'
    specification = importlib.util.spec_from_file_location('original_genomic_environment', str(worker_path))
    worker = importlib.util.module_from_spec(specification); specification.loader.exec_module(worker)
    (np, tf, shap, dinuc_shuffle), runtime = worker.environment(args.fork_root)
    # Load only the unchanged function definition from the original licensed notebook.
    notebook = json.loads(args.notebook.read_bytes())
    cell = next(''.join(c['source']) for c in notebook['cells'] if 'def combine_mult_and_diffref(' in ''.join(c.get('source', [])))
    parsed = ast.parse(cell[cell.index('def combine_mult_and_diffref('):])
    scope = {'np': np}; exec(compile(ast.Module(body=[parsed.body[0]]), '<unchanged original genomic callback>', 'exec'), scope)
    combine = scope['combine_mult_and_diffref']
    cases = [('linear-multioutput', 17, 2, 2, 'EXPLICIT_MODELS_EQUAL_MEAN', False),
             ('cnn-complete-1001', 1001, 2, 1, 'EXPLICIT_MODELS_EQUAL_MEAN', True),
             ('p067-complete-ten-folds', 1001, 1, 10, 'P067_TEN_FOLDS', True),
             ('p138-complete-six-results', 1001, 2, 6, 'P138_SIX_RESULTS_PER_TISSUE', True)]
    results = []
    for case, length, outputs, models, average, nonlinear in cases:
        work = output/case; work.mkdir(); inputs = work/'inputs'; inputs.mkdir()
        rng = np.random.RandomState(774312)
        first = ''.join(np.array(list('ACGT'))[rng.randint(0, 4, length)])
        sequences = [first, first, ''.join(np.array(list('ACGT'))[rng.randint(0, 4, length)]),
                     ''.join('N' if i % 11 == 0 else first[i] for i in range(length)), first[:-1]+'N', 'A'*length]
        headers = ['full row label', 'duplicate label', 'duplicate label', 'N-rich row', 'terminal N', 'homopolymer']
        fasta = inputs/'sequences.fa'
        with fasta.open('x', encoding='utf8', newline='\n') as stream:
            stream.write(''.join('>'+label+'\n'+sequence+'\n' for label, sequence in zip(headers, sequences)))
        declarations = []
        for index in range(models):
            model = make_model(tf, np, length, outputs, index, nonlinear)
            architecture, weights = inputs/('model-'+str(index)+'.json'), inputs/('model-'+str(index)+'.h5')
            with architecture.open('x', encoding='utf8', newline='\n') as stream: stream.write(model.to_json())
            model.save_weights(str(weights))
            declarations.append(dict(label='fold/replicate '+str(index), architecture=str(architecture), weights=str(weights)))
        request = dict(schema_version=1, operation='GENOMIC_DEEP_SHAP_DINUC100', runtime=str(args.binding.resolve()),
                       fasta=str(fasta), models=declarations, output_names=['class '+str(i) for i in range(outputs)],
                       averaging=average, seed=1234, capacities=CAPS)
        write(work/'request.json', request)
        print('Running complete packaged control', case, flush=True)
        invoke(args.java, args.jar, ['--request', work/'request.json', '--out', work/'capture'], work/'run')
        capture = work/'capture'
        invoke(args.java, args.jar, ['--verify', capture], work/'verify')
        alphabet = np.identity(5, dtype=np.float32)[:, :4]
        x = np.array([alphabet[np.array(['ACGTN'.index(c) for c in sequence])] for sequence in sequences])
        reference_inputs = []
        for original in x:
            stream = np.random.RandomState(1234)
            reference_inputs.append(np.array([dinuc_shuffle(original, rng=stream) for _ in range(100)]))
        expected_models = []; source_values = 0; largest_difference = 0.0
        for index, declaration in enumerate(declarations):
            tf.keras.backend.clear_session(); tf.reset_default_graph()
            session = tf.Session(config=tf.ConfigProto(intra_op_parallelism_threads=1, inter_op_parallelism_threads=1, device_count={'GPU': 0}))
            tf.keras.backend.set_session(session); tf.keras.backend.set_learning_phase(0)
            try:
                original_model = tf.keras.models.model_from_json(Path(declaration['architecture']).read_text())
                original_model.load_weights(declaration['weights'])
                counter = [0]
                def background(original_modes):
                    row = counter[0] % len(x); counter[0] += 1
                    assert np.array_equal(original_modes[0], x[row])
                    return [reference_inputs[row]]
                explainer = shap.DeepExplainer((original_model.inputs[0], original_model.outputs[0]), background,
                    session=session, combine_mult_and_diffref=combine)
                expected = np.asarray(explainer.shap_values(x)); assert counter[0] == outputs*len(x)
                predictions = session.run(original_model.outputs[0], {original_model.inputs[0]: x})
                baseline = np.asarray([session.run(original_model.outputs[0], {original_model.inputs[0]: refs}).mean(0) for refs in reference_inputs])
                for kind, values in [('hypothetical', expected), ('predictions', predictions), ('background-mean', baseline)]:
                    actual = np.fromfile(str(capture/'source'/('model-'+str(index)+'-'+kind+'.f64le')), dtype='<f8').reshape(values.shape)
                    np.testing.assert_allclose(actual, values, rtol=2e-11, atol=2e-11)
                    largest_difference = max(largest_difference, float(np.max(np.abs(actual-values)))); source_values += values.size
                expected_models.append(expected)
            finally:
                session.close()
        expected_hypothetical = np.mean(expected_models, axis=0)
        expected_observed = np.mean([value*x[None, :, :, :] for value in expected_models], axis=0)
        for name, expected in [('hypothetical-mean', expected_hypothetical), ('contributions-mean', expected_observed)]:
            actual = np.fromfile(str(capture/'native'/(name+'.f64le')), dtype='<f8').reshape(expected.shape)
            np.testing.assert_allclose(actual, expected, rtol=2e-11, atol=2e-11)
        summary = json.loads((capture/'native/SUMMARY.json').read_bytes())
        assert summary['rows'] == 6 and summary['original_model_results'] == models
        invoke(args.java, args.jar, ['--replay-original', capture, '--runtime', args.binding, '--out', work/'fresh-replay'], work/'replay')
        result = dict(case=case, complete_rows=6, sequence_length=length, complete_models=models, complete_outputs=outputs,
                      reference_sequences_per_input=100, complete_original_values_compared=int(source_values),
                      complete_native_values_compared=int(expected_hypothetical.size+expected_observed.size),
                      maximum_absolute_original_difference=largest_difference, native_saved_replay='PASS',
                      fresh_original_replay='PASS',
                      all_original_rows_models_classes_bases_retained=True, biological_dataset=False)
        results.append(result); write(work/'COMPARISON.json', result); print(json.dumps(result), flush=True)
    value = dict(status='PASS_COMPLETE_ORIGINAL_GENOMIC_DEEP_SHAP_WORKFLOW_CONTROLS', runtime=runtime,
        cases=results, producing_jar=pin(args.jar), original_notebook=pin(args.notebook),
        complete_original_values_compared=sum(c['complete_original_values_compared'] for c in results),
        complete_native_values_compared=sum(c['complete_native_values_compared'] for c in results),
        tolerance=dict(relative=2e-11, absolute=2e-11), author_recipe_reproduced=False, whole_goal_complete=False)
    write(output/'SUMMARY.json', value); print(json.dumps(value), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['java', 'jar', 'binding', 'fork-root', 'notebook', 'out']: parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args(); args.java=args.java.resolve(); args.jar=args.jar.resolve(); controls(args)
