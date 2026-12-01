"""Whole chr22 native GLIMPSE workflow versus unchanged original tools.

Uses all source tutorial reference samples/sites after its prescribed preparation,
the complete original NA12878 1x BAM, and whole-chromosome likelihoods. No extra
read, sample or genomic subset is taken. This is software qualification, not an
author-data reproduction or biological accuracy assessment. Whole mode runs
fresh originals on the same host. Public-native mode executes the public JAR
command against the full independently pinned original run46496083105 outputs;
it verifies identical public inputs and the complete ordered reference samples.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.request


ACTION = ('Read WARNINGS.md, FAILURE.json and every original/native process log. '
          'SKIP3: a prerequisite is unavailable or forbidden; skip dependent '
          'analysis and supply the exact permitted runtime/public source files. '
          'FAIL2: invalid data, integrity, capacity, process or comparison failure; '
          'no complete workflow is admitted. Diagnose the cause and retry in a '
          'NEW path without refreshing identities or repairing scientific values. '
          'Keep local WSL disabled. Software agreement does not establish '
          'biological accuracy or reproduce an author cohort.')


class Unavailable(Exception):
    pass


def pin(path, algorithm='sha256'):
    digest = hashlib.new(algorithm)
    count = 0
    with path.open('rb') as stream:
        while data := stream.read(1048576):
            count += len(data)
            digest.update(data)
    return dict(bytes=count, **{algorithm: digest.hexdigest()})


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    with path.open('x', encoding='utf8') as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write('\n')


def main(args):
    root = args.out.resolve()
    root.mkdir()
    args.created_output = True
    (root / 'WARNINGS.md').write_text('INCOMPLETE WHOLE WORKFLOW CONTROLS\n\n' + ACTION + '\n', encoding='utf8')
    assets = root / 'source-inputs'
    assets.mkdir()
    commands = root / 'commands'
    commands.mkdir()
    originals = root / 'original-results'
    originals.mkdir()
    history = []
    started = time.monotonic()
    producing_jar = pin(args.jar)
    if not sys.platform.startswith('linux') or not shutil.which('bcftools') or not shutil.which('bgzip'):
        raise Unavailable('Supply permitted Linux x86_64 AVX2, bcftools 1.13 and tabix/bgzip prerequisites')
    binding = read(args.binding)
    runtime = Path(binding['root'])
    profile = read(runtime / 'PROFILES.json')['profiles'][args.edition]

    def run(label, argv, stdout=None, timeout=3600, expected_exit=0):
        remaining = min(timeout, 10000 - (time.monotonic() - started))
        assert remaining > 0, 'Complete original/native control wall capacity exceeded'
        out = stdout if stdout is not None else commands / f'{len(history):04d}-{label}.stdout'
        err = commands / f'{len(history):04d}-{label}.stderr'
        argv = [str(x) for x in argv]
        tick = time.monotonic()
        print(json.dumps(dict(event='START', label=label, command=argv)), flush=True)
        with out.open('xb') as outf, err.open('xb') as errf:
            process = subprocess.Popen(argv, cwd=root, stdout=outf, stderr=errf, start_new_session=True,
                                       env=dict(os.environ, LC_ALL='C', LANG='C'))
            try:
                while True:
                    left = remaining - (time.monotonic() - tick)
                    if left <= 0:
                        raise subprocess.TimeoutExpired(argv, remaining)
                    try:
                        code = process.wait(timeout=min(60, left))
                        break
                    except subprocess.TimeoutExpired:
                        stage_records = list((root / 'native-cohort' / 'workspace').glob('task-*/processes/*'))
                        print(json.dumps(dict(event='RUNNING', label=label, seconds=int(time.monotonic()-tick),
                                              native_process_records=len(stage_records))), flush=True)
            except BaseException:
                if process.poll() is None:
                    os.killpg(process.pid, signal.SIGTERM)
                    try:
                        process.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid, signal.SIGKILL)
                        process.wait()
                raise
        record = dict(label=label, command=argv, exit_code=code, seconds=time.monotonic()-tick,
                      stdout=str(out.relative_to(root)), stderr=str(err.relative_to(root)))
        history.append(record)
        write(commands / f'{len(history)-1:04d}-{label}.json', record)
        print(json.dumps(dict(event='END', label=label, exit_code=code, seconds=record['seconds'])), flush=True)
        if code == 3 and expected_exit != 3:
            raise Unavailable(label + ': ' + err.read_text(errors='replace')[-5000:])
        assert code == expected_exit, (label, code, err.read_text(errors='replace')[-5000:])
        return out

    def java(driver, label, *arguments):
        return run(label, [args.java, '-Xmx3g', '-cp', str(args.jar)+os.pathsep+str(args.probe_classes),
                           'org.jlinalg.cli.'+driver, *arguments])

    def binary(role):
        record = profile['executables'][role]
        path = runtime / 'bin' / record['file']
        assert pin(path) == {k: record[k] for k in ['bytes', 'sha256']}
        return path

    def download(url, destination, expected):
        print(json.dumps(dict(event='DOWNLOAD', url=url, bytes=expected['bytes'])), flush=True)
        try:
            request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-whole-GLIMPSE-workflow-control'})
            with urllib.request.urlopen(request, timeout=90) as inp, destination.open('xb') as out:
                count = 0
                while data := inp.read(1048576):
                    count += len(data)
                    assert count <= expected['bytes'], 'Complete original source download exceeds pinned byte count'
                    out.write(data)
        except (urllib.error.URLError, TimeoutError, PermissionError) as error:
            raise Unavailable('Exact original public prerequisite unavailable: '+url) from error
        assert pin(destination) == expected, 'Complete original source bytes differ: '+url
        return destination

    def source_file(name):
        record = profile['complete_source_payload'][name]
        assert record['kind'] == 'file'
        return download('https://raw.githubusercontent.com/odelaneau/GLIMPSE/'+profile['source_commit']+'/'+name,
                        assets / Path(name).name, {k: record[k] for k in ['bytes', 'sha256']})

    version = run('original-bcftools-version', ['bcftools', '--version']).read_text()
    if not version.startswith('bcftools 1.13\n'):
        raise Unavailable('Supply original Ubuntu22 bcftools 1.13; this control does not substitute preprocessing versions')
    java('GlimpseRuntimeProbe', 'verify-original-runtime', args.binding, args.edition, root/'runtime-before', 'verify')
    bam = source_file('tutorial/NA12878_1x_bam/NA12878.bam')
    bai = source_file('tutorial/NA12878_1x_bam/NA12878.bam.bai')
    genetic_map = source_file('maps/genetic_maps.b38/chr22.b38.gmap.gz')
    name = 'CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.filtered.shapeit2-duohmm-phased.vcf.gz'
    url = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'
    raw = download(url+name, assets/name, dict(bytes=519930289, sha256='70ff24cfd01eab24c6f4c6e825f55a2b3475ff595f6e12e179c4ef06b9cc4df6'))
    raw_index = download(url+name+'.tbi', assets/(name+'.tbi'), dict(bytes=36526, sha256='4395e90643cfb7783ca51e2a8c159be21818be60500e909fe023e0fbeb68ab4f'))
    assert pin(raw, 'md5')['md5'] == 'aaf19d9c7ffcd86b34275899ddc898e7'
    assert pin(raw_index, 'md5')['md5'] == 'b7da8d96ae7e24f75133c41e9854a895'
    original_inputs = {str(p): pin(p) for p in [bam, bai, genetic_map, raw, raw_index]}
    normalized = assets/'source-normalized.bcf'
    reference = assets/'reference.prepared.excluding_NA12878_NA12891_NA12892.bcf'
    run('source-reference-normalization', ['bcftools', 'norm', '-m', '-any', raw, '-Ob', '-o', normalized])
    run('source-reference-exclusions', ['bcftools', 'view', '-m', '2', '-M', '2', '-v', 'snps', '-s',
                                      '^NA12878,NA12891,NA12892', normalized, '-Ob', '-o', reference])
    run('index-reference', ['bcftools', 'index', reference])
    names_file = run('complete-reference-samples', ['bcftools', 'query', '-l', reference])
    names = names_file.read_text().splitlines()
    count = int(run('complete-reference-variant-count', ['bcftools', 'index', '-n', reference]).read_text())
    assert len(names) == 3199 and count == 929834
    assert not {'NA12878', 'NA12891', 'NA12892'}.intersection(names)
    sites = assets/'source-whole-sites.vcf.gz'
    run('source-whole-sites', ['bcftools', 'view', '-G', reference, '-Oz', '-o', sites])
    run('index-sites', ['bcftools', 'index', sites])
    request = read(args.template)
    assert request['edition'] == args.edition and len(request['tasks']) == 1
    request['runtime_binding'] = str(args.binding)
    task = request['tasks'][0]
    task['reference'].update(file=str(reference), index=str(reference)+'.csi')
    task['genetic_map'] = str(genetic_map)
    if args.edition == '1.1.1':
        fasta = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz')
        fai = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz.fai')
        gzi = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz.gzi')
        original_inputs.update({str(p): pin(p) for p in [fasta, fai, gzi]})
        positions, packed = assets/'sites.tsv', assets/'sites.tsv.gz'
        run('source-whole-allele-positions', ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF,%ALT\n', sites], positions)
        run('source-compress-allele-positions', ['bgzip', '-c', positions], packed)
        run('source-index-allele-positions', ['tabix', '-s1', '-b2', '-e2', packed])
        pileup, likelihoods = assets/'whole-pileup.bcf', assets/'NA12878.chr22.1x.vcf.gz'
        run('source-whole-genotype-likelihoods', ['bcftools', 'mpileup', '-f', fasta, '-I', '-E', '-a', 'FORMAT/DP',
                                               '-T', sites, '-r', 'chr22', bam, '-Ou', '-o', pileup])
        run('source-whole-multiallelic-caller', ['bcftools', 'call', '-Aim', '-C', 'alleles', '-T', packed,
                                              pileup, '-Oz', '-o', likelihoods])
        run('source-index-likelihoods', ['bcftools', 'index', likelihoods])
        task['target']['variants'].update(file=str(likelihoods), index=str(likelihoods)+'.csi', format='VCF_BGZF')
        task['fasta'] = dict(file=str(fasta), fai=str(fai), gzi=str(gzi), format='FASTA_BGZF')
        task['reference_allele_policy'] = 'REQUIRE_MATCH'
    else:
        task['target']['alignments'][0].update(file=str(bam), index=str(bai))
    public_inputs = {Path(path).name: value for path, value in original_inputs.items()}
    original_inputs.update({str(p): pin(p) for p in [reference, Path(str(reference)+'.csi')]})
    if args.edition == '1.1.1':
        original_inputs.update({str(p): pin(p) for p in [likelihoods, Path(str(likelihoods)+'.csi')]})
    request_file = root/'whole-cohort-request.json'
    write(request_file, request)
    refusal_report = None
    if args.mode in ('negative-only','qualify'):
        cases = []

        def refusal(name, edited, code, before_analysis=True):
            path, output = root/(name+'-request.json'), root/name
            write(path, edited)
            run(name, [args.java, '-Xmx3g', '-cp', args.jar, 'org.jlinalg.cli.GlimpseToolsCli',
                       '--request', path, '--out', output], expected_exit=code, timeout=2400)
            assert not (output/'COMPLETED.json').exists(), 'A refused cohort admitted a completed prefix'
            failure = read(output/'FAILURE.json')
            assert failure['status'] == ('SKIP3' if code == 3 else 'FAIL2') and not failure['complete_cohort']
            processes = list(output.glob('workspace/task-*/processes/*/process.json'))
            if before_analysis:
                assert not processes and not list(output.glob('workspace/task-*/chunks.txt')), 'Source analysis started before whole cohort preflight passed'
            else:
                assert len(processes) == 1
                process = read(processes[0])
                assert process['owned_live_after_cleanup'] == [] and process['status'] == 'FAIL2-retained-no-result'
            cases.append(dict(case=name, exit_code=code, failure=failure, original_processes=len(processes)))
            return output, failure

        def clone():
            return json.loads(json.dumps(request))

        changed = clone()
        changed['runtime_binding'] = str(root/'missing-permitted-runtime-binding.json')
        refusal('negative-missing-runtime', changed, 3)
        changed = clone()
        changed['limits']['variants'] = 1
        _, failure = refusal('negative-whole-record-capacity', changed, 2)
        assert 'capacity' in str(failure).lower()
        changed = clone()
        late = json.loads(json.dumps(changed['tasks'][0]))
        late['id'] = 'late independently corrupted reference index'
        corrupt = assets/'independently-corrupted-reference.csi'
        corrupt.write_bytes(b'not-an-original-index\n')
        late['reference']['index'] = str(corrupt)
        changed['tasks'].append(late)
        output, failure = refusal('negative-late-task-index', changed, 2)
        assert (output/'workspace/task-000001/expected-markers.bin').is_file(), 'First complete task preflight was not reached'
        assert (output/'inputs/task-000002/reference.bcf.csi').read_bytes() == corrupt.read_bytes()
        assert any(term in str(failure).lower() for term in ['index', 'csi'])
        changed = clone()
        changed['limits']['process']['wall_ms'] = 1
        _, failure = refusal('negative-owned-process-wall', changed, 2, before_analysis=False)
        assert 'wall' in str(failure).lower()
        assert pin(args.jar) == producing_jar and all(pin(Path(path)) == expected for path, expected in original_inputs.items())
        report = dict(status='PASS_COMPLETE_COHORT_REFUSAL_CONTROLS', edition=args.edition, producing_jar=producing_jar,
                      original_inputs=original_inputs, cases=cases, commands=history, original_reference_samples=len(names),
                      original_reference_variants=count, extra_input_subsets=False, whole_goal_complete=False,
                      automatic_catalog_credit=0, author_recipe_reproduced=False, biological_accuracy_proven=False)
        refusal_report = report
        write(root/'REFUSAL-CONTROLS.json', report)
        if args.mode == 'negative-only':
            (root/'WARNINGS.md').write_text('PASS: COMPLETE COHORT REFUSAL CONTROLS ONLY\n\n'+ACTION+'\n', encoding='utf8')
            write(root/'COMPLETED.json', report)
            print(json.dumps(dict(status=report['status'], edition=args.edition, cases=len(cases))), flush=True)
            return
    historical_inputs = {}
    if args.mode == 'public-native':
        if args.original is None or args.original_identities is None or not (args.original/'COMPLETED.json').is_file():
            raise Unavailable('Supply the complete original baseline artifact from run46496083105 and committed original identity record')
        baseline = read(args.original/'COMPLETED.json')
        assert baseline['status'] == 'COMPLETE_ORIGINAL_GLIMPSE_TUTORIAL_BASELINE_ONLY'
        assert baseline['edition'] == args.edition and baseline['source_commit'] == profile['source_commit']
        assert baseline['original_inputs'] == public_inputs, 'Whole original public input bytes differ from the historical baseline'
        assert baseline['reference_samples'] == len(names) and baseline['reference_variants'] == count
        assert baseline['reference_sample_list_pin'] == pin(names_file), 'Whole ordered reference sample population differs'
        assert baseline['preprocessing_bcftools_version'] == version
        checks = [x for x in read(args.original_identities)['windows_complete_original_csi_checks'] if x['edition'] == args.edition]
        assert len(checks) == (2 if args.edition == '1.1.1' else 1)
        for item in checks:
            path = args.original/'original-results'/('original-'+item['stage']+'.bcf')
            index = Path(str(path)+'.csi')
            assert pin(path)['sha256'] == item['bcf_sha256'] and pin(index)['sha256'] == item['csi_sha256']
            historical_inputs.update({str(p): pin(p) for p in [path,index]})
        for path in [args.original/'COMPLETED.json',args.original/'original-results/chunks.chr22.txt']:
            historical_inputs[str(path)] = pin(path)
    native_command = ([args.java, '-Xmx3g', '-jar', args.jar, 'glimpse-tools'] if args.mode in ('public-native','qualify') else
                      [args.java, '-Xmx3g', '-cp', args.jar, 'org.jlinalg.cli.GlimpseToolsCli'])
    run('complete-native-cohort-workflow', [*native_command,
                                          '--request', request_file, '--out', root/'native-cohort'], timeout=8000)
    complete = read(root/'native-cohort/COMPLETED.json')
    assert complete['status'] == 'COMPLETE_ORIGINAL_GLIMPSE_DECLARED_COHORT' and complete['tasks'] == 1
    task_result = read(root/'native-cohort/RESULTS.json')[0]
    expected_count = 929834 if args.edition == '1.1.1' else 928514
    assert task_result['records'] == expected_count and task_result['complete']
    native_dir = root/'native-cohort/workspace/task-000001'

    # Fresh direct original runs use source-prescribed commands, independently
    # of native argv construction, input captures, sample files and output checks.
    chunks = originals/'chunks.chr22.txt'
    if args.mode == 'public-native':
        shutil.copyfile(args.original/'original-results/chunks.chr22.txt',chunks)
    else:
        argv = [binary('chunk'), '--input', sites, '--region', 'chr22', '--output', chunks]
        argv += ['--window-size', '1000000', '--buffer-size', '200000'] if args.edition == '1.1.1' else ['--sequential', '--map', genetic_map]
        run('original-complete-chromosome-chunks', argv)
    rows = [line.split() for line in chunks.read_text().splitlines()]
    native_chunks = [line.split() for line in (native_dir/'chunks.txt').read_text().splitlines()]
    assert rows == native_chunks, 'Whole original/native chunk definitions or source metrics differ'
    assert len(rows) == (28 if args.edition == '1.1.1' else 16)
    ligated = originals/'original-ligated.bcf'
    if args.mode == 'public-native':
        for suffix in ['', '.csi']:
            shutil.copyfile(args.original/('original-results/original-ligated.bcf'+suffix),Path(str(ligated)+suffix))
    else:
        phases = []
        for i, row in enumerate(rows):
            target = originals/f'original-phase-{i:04d}.bcf'
            if args.edition == '1.1.1':
                argv = [binary('phase'), '--input', likelihoods, '--reference', reference, '--map', genetic_map,
                        '--main', '15', '--input-region', row[2], '--output-region', row[3], '--output', target]
            else:
                prefix = assets/f'original-split-{i:04d}'
                run(f'original-split-reference-{i:04d}', [binary('split_reference'), '--reference', reference, '--map', genetic_map,
                                                        '--input-region', row[2], '--output-region', row[3], '--output', prefix])
                chromosome, interval = row[2].split(':')
                begin, end = interval.split('-')
                split = Path(str(prefix)+f'_{chromosome}_{begin}_{end}.bin')
                assert split.is_file() and split.stat().st_size > 0
                argv = [binary('phase'), '--bam-file', bam, '--reference', split, '--output', target]
            run(f'original-phase-{i:04d}', argv)
            assert target.is_file() and target.stat().st_size > 0
            phases.append(target)
        manifest = originals/'ordered-complete-phase-list.txt'
        manifest.write_text(''.join(str(p)+'\n' for p in phases), encoding='utf8')
        run('original-whole-ligation', [binary('ligate'), '--input', manifest, '--output', ligated])
        if not Path(str(ligated)+'.csi').is_file():
            run('index-original-ligated', ['bcftools', 'index', ligated])
    comparisons = []

    def compare(label, native, upstream):
        output = root/(label+'.json')
        java('GlimpsePosteriorsProbe', label, '--compare', native, str(native)+'.csi', upstream, str(upstream)+'.csi', output)
        result = read(output)
        assert result['records'] == expected_count and result['all_INFO_and_FORMAT_payload_bits_compared']
        comparisons.append(dict(label=label, report=result, native=pin(native), original=pin(upstream)))

    compare('WHOLE-LIGATED-COMPARISON', native_dir/'original-ligated.bcf', ligated)
    final = ligated
    if args.edition == '1.1.1':
        solved = originals/'original-solved.bcf'
        if args.mode == 'public-native':
            for suffix in ['', '.csi']:
                shutil.copyfile(args.original/('original-results/original-sampled.bcf'+suffix),Path(str(solved)+suffix))
        else:
            run('original-whole-solve', [binary('sample'), '--input', ligated, '--solve', '--output', solved])
            if not Path(str(solved)+'.csi').is_file():
                run('index-original-solved', ['bcftools', 'index', solved])
        compare('WHOLE-SOLVED-COMPARISON', native_dir/'original-solved.bcf', solved)
        final = originals/'original-phased-with-GP.bcf'
        run('original-bcftools-associate-GP', ['bcftools', 'annotate', '-a', ligated, '-c', 'FORMAT/GP', solved, '-Ob', '-o', final])
        run('index-original-phased-GP', ['bcftools', 'index', final])
    native_final = root/'native-cohort'/task_result['final_bcf']
    compare('WHOLE-FINAL-COMPARISON', native_final, final)
    java('GlimpseBcfProbe', 'complete-native-final-witness', native_final, root/'FINAL-NATIVE-BCF.json')
    java('GlimpseRuntimeProbe', 'recheck-original-runtime', args.binding, args.edition, root/'runtime-after', 'verify')
    assert pin(args.jar) == producing_jar
    assert all(pin(Path(path)) == expected for path, expected in original_inputs.items())
    assert all(pin(Path(path)) == expected for path, expected in historical_inputs.items())
    report = dict(status=('PASS_COMPLETE_PUBLIC_NATIVE_WORKFLOW_VERSUS_FRESH_ORIGINALS_WITH_REFUSALS' if args.mode == 'qualify' else
                          'PASS_COMPLETE_PUBLIC_NATIVE_WORKFLOW_VERSUS_WHOLE_ORIGINAL_BASELINE' if args.mode == 'public-native' else
                          'PASS_COMPLETE_NATIVE_WORKFLOW_VERSUS_FRESH_ORIGINALS'), edition=args.edition,
                  source_commit=profile['source_commit'], producing_jar=producing_jar, original_inputs=original_inputs,
                  public_jar_entrypoint=args.mode in ('public-native','qualify'), historical_original_run=(46496083105 if historical_inputs else None),
                  historical_original_inputs=historical_inputs,
                  complete_cohort_refusal_controls=refusal_report,
                  source_reference_preparation='norm -m -any; source biallelic SNP selection; exclude NA12878/NA12891/NA12892; no additional subsetting',
                  reference_samples=len(names), reference_variants=count, complete_chunks=len(rows),
                  comparisons=comparisons, native_complete=complete, bcftools_version=version, commands=history,
                  author_recipe_reproduced=False, biological_accuracy_proven=False, extra_input_subsets=False,
                  automatic_catalog_credit=0, whole_goal_complete=False)
    (root/'WARNINGS.md').write_text('PASS: WHOLE SOURCE TUTORIAL WORKFLOW SOFTWARE COMPARISON\n\n'+ACTION+'\n', encoding='utf8')
    write(root/'COMPLETED.json', report)
    print(json.dumps(dict(status=report['status'], edition=args.edition, records=expected_count, comparisons=len(comparisons))), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ['binding', 'out', 'jar', 'java', 'probe-classes', 'template']:
        parser.add_argument('--'+option, type=Path, required=True)
    parser.add_argument('--edition', choices=['1.1.1', '2.0.1'], required=True)
    parser.add_argument('--mode', choices=['whole', 'negative-only', 'public-native', 'qualify'], default='whole')
    parser.add_argument('--original', type=Path)
    parser.add_argument('--original-identities', type=Path)
    arguments = parser.parse_args()
    arguments.created_output = False
    try:
        main(arguments)
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        if arguments.created_output:
            write(arguments.out/'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2', cause=repr(error),
                                                    complete_workflow=False, required_action=ACTION, catalog_credit=0))
            with (arguments.out/'WARNINGS.md').open('a', encoding='utf8') as stream:
                stream.write('\n'+('SKIP3 - DEPENDENT ANALYSIS SKIPPED: ' if code == 3 else 'FAIL2 - NO COMPLETE RESULT: ')+repr(error)+'\n')
        print(repr(error)+'\n'+ACTION, file=sys.stderr)
        sys.exit(code)
