"""Execute complete upstream chr22 tutorial inputs as original imputation baselines.

This does not qualify an OmicsMatic analysis adapter or reproduce any paper.
All source-prescribed reference normalization/exclusions are recorded explicitly.
No extra genomic/read/sample subset is taken to obtain a passing trial.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import urllib.request
import urllib.error

ACTION = ('Read WARNINGS.md, FAILURE.json and every original command log. '
          'SKIP3 means a public prerequisite is missing or forbidden: skip '
          'dependent analysis and supply the exact source-commit files and '
          'original reference filenames/checksums on a permitted host. Keep '
          'local WSL disabled. FAIL2 means invalid data, integrity, capacity or '
          'process failure: retain inputs and partial outputs, diagnose, and '
          'retry only in a NEW path. A process exit zero is not completion. '
          'These are original software baselines, not author data reproduction '
          'or a qualified OmicsMatic imputation adapter.')


class Unavailable(Exception):
    pass


def pin(path, md5=False):
    digest = hashlib.md5() if md5 else hashlib.sha256()
    count = 0
    with path.open('rb') as stream:
        while data := stream.read(1048576):
            count += len(data)
            digest.update(data)
    return dict(bytes=count, **({'md5': digest.hexdigest()} if md5 else {'sha256': digest.hexdigest()}))


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    with path.open('x', encoding='utf8') as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write('\n')


def main(args):
    root = args.out.resolve()
    root.mkdir()
    (root / 'WARNINGS.md').write_text('INCOMPLETE ORIGINAL SOFTWARE BASELINE\n\n' + ACTION + '\n', encoding='utf8')
    commands = []
    binding = read(args.binding)
    runtime = Path(binding['root'])
    document = read(runtime / 'PROFILES.json')
    profile = document['profiles'][args.edition]
    expected_jar = read(args.qualification)['actual_producing_jar']
    assert pin(args.jar) == expected_jar
    assets = root / 'source-inputs'
    assets.mkdir()
    results = root / 'original-results'
    results.mkdir()
    command_dir = root / 'commands'
    command_dir.mkdir()
    started = time.monotonic()

    def run(label, command, stdout=None):
        assert time.monotonic() - started < 7200, 'Whole original baseline wall capacity exceeded'
        index = len(commands)
        out = stdout if stdout is not None else command_dir / f'{index:04d}-{label}.stdout'
        err = command_dir / f'{index:04d}-{label}.stderr'
        command = [str(x) for x in command]
        tick = time.monotonic()
        with out.open('xb') as outf, err.open('xb') as errf:
            process = subprocess.Popen(command, cwd=root, stdout=outf, stderr=errf,
                                       start_new_session=True, env=dict(os.environ, LC_ALL='C', LANG='C'))
            try:
                code = process.wait(timeout=min(1800, max(1, 7200 - int(tick - started))))
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                raise
        record = dict(label=label, command=command, exit_code=code, seconds=time.monotonic() - tick,
                      stdout=str(out.relative_to(root)), stderr=str(err.relative_to(root)))
        commands.append(record)
        write(command_dir / f'{index:04d}-{label}.json', record)
        assert code == 0, (label, code, err.read_text(errors='replace')[-2000:])
        return out

    def binary(role):
        record = profile['executables'][role]
        path = runtime / 'bin' / record['file']
        assert pin(path) == {k: record[k] for k in ['bytes', 'sha256']}
        return path

    def download(url, destination, maximum, expected=None, official_md5=None):
        request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-whole-original-GLIMPSE-control'})
        try:
            with urllib.request.urlopen(request, timeout=90) as inp, destination.open('xb') as out:
                count = 0
                while data := inp.read(1048576):
                    count += len(data)
                    assert count <= maximum, 'Whole declared original download exceeds capacity'
                    out.write(data)
        except (urllib.error.URLError, TimeoutError, PermissionError) as error:
            raise Unavailable('Exact public prerequisite unavailable: ' + url) from error
        if expected is not None:
            assert pin(destination) == expected
        if official_md5 is not None:
            assert pin(destination, True)['md5'] == official_md5, 'Original tutorial reference MD5 differs'
        return destination

    def source_file(name):
        record = profile['complete_source_payload'][name]
        assert record['kind'] == 'file'
        dest = assets / Path(name).name
        return download('https://raw.githubusercontent.com/odelaneau/GLIMPSE/' + profile['source_commit'] + '/' + name,
                        dest, record['bytes'], {k: record[k] for k in ['bytes', 'sha256']})

    try:
        run('verify-original-runtime', [args.java, '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
            'org.jlinalg.cli.GlimpseRuntimeProbe', args.binding, args.edition, root / 'runtime-before', 'verify'])
        version = run('bcftools-version', ['bcftools', '--version'])
        bam = source_file('tutorial/NA12878_1x_bam/NA12878.bam')
        bai = source_file('tutorial/NA12878_1x_bam/NA12878.bam.bai')
        genetic_map = source_file('maps/genetic_maps.b38/chr22.b38.gmap.gz')
        ref_name = 'CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.filtered.shapeit2-duohmm-phased.vcf.gz'
        base = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'
        raw_ref = download(base + ref_name, assets / ref_name, 1000000000, official_md5='aaf19d9c7ffcd86b34275899ddc898e7')
        raw_index = download(base + ref_name + '.tbi', assets / (ref_name + '.tbi'), 16000000,
                             official_md5='b7da8d96ae7e24f75133c41e9854a895')
        original_inputs = {p.name: pin(p) for p in [bam, bai, genetic_map, raw_ref, raw_index]}
        normalized = assets / 'source-normalized.bcf'
        reference = assets / '1000GP.chr22.noNA12878.bcf'
        run('source-reference-normalization', ['bcftools', 'norm', '-m', '-any', raw_ref, '-Ob', '-o', normalized])
        run('source-reference-exclusions', ['bcftools', 'view', '-m', '2', '-M', '2', '-v', 'snps',
            '-s', '^NA12878,NA12891,NA12892', normalized, '-Ob', '-o', reference])
        run('index-reference', ['bcftools', 'index', '-f', reference])
        sample_list = run('whole-reference-sample-list', ['bcftools', 'query', '-l', reference])
        reference_count = run('whole-reference-record-count', ['bcftools', 'index', '-n', reference])
        sites = assets / '1000GP.chr22.sites.vcf.gz'
        run('source-whole-sites', ['bcftools', 'view', '-G', reference, '-Oz', '-o', sites])
        run('index-sites', ['bcftools', 'index', '-f', sites])
        chunks = results / 'chunks.chr22.txt'
        chunk_command = [binary('chunk'), '--input', sites, '--region', 'chr22', '--output', chunks]
        if args.edition == '1.1.1':
            fasta = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz')
            fai = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz.fai')
            gzi = source_file('tutorial/reference_genome/hs38DH.chr22.fa.gz.gzi')
            original_inputs.update({p.name: pin(p) for p in [fasta, fai, gzi]})
            positions = assets / 'sites.tsv'
            packed = assets / 'sites.tsv.gz'
            run('source-whole-allele-positions', ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF,%ALT\n', sites], positions)
            run('source-compress-allele-positions', ['bgzip', '-c', positions], packed)
            run('index-allele-positions', ['tabix', '-s1', '-b2', '-e2', packed])
            pileup = assets / 'whole-pileup.bcf'
            likelihoods = assets / 'NA12878.chr22.1x.vcf.gz'
            run('source-whole-genotype-likelihoods', ['bcftools', 'mpileup', '-f', fasta, '-I', '-E', '-a', 'FORMAT/DP',
                '-T', sites, '-r', 'chr22', bam, '-Ou', '-o', pileup])
            run('source-whole-multiallelic-caller', ['bcftools', 'call', '-Aim', '-C', 'alleles', '-T', packed,
                pileup, '-Oz', '-o', likelihoods])
            run('index-likelihoods', ['bcftools', 'index', '-f', likelihoods])
            chunk_command += ['--window-size', '1000000', '--buffer-size', '200000']
        else:
            chunk_command += ['--sequential', '--map', genetic_map]
        run('original-whole-chromosome-chunks', chunk_command)
        rows = [line.split() for line in chunks.read_text().splitlines()]
        assert rows and all(len(x) == (6 if args.edition == '1.1.1' else 8) and int(x[0]) == i
                            for i, x in enumerate(rows)), 'Incomplete original chunk manifest'
        run('whole-native-chunk-manifest-read', [args.java, '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
            'org.jlinalg.cli.GlimpseBcfProbe', '--chunks', args.edition, chunks, results / 'CHUNKS-NATIVE-DIAGNOSTIC.json'])
        chunk_read = read(results / 'CHUNKS-NATIVE-DIAGNOSTIC.json')
        assert chunk_read['reported_variant_rows'] == int(reference_count.read_text()), 'Whole original chunk marker population differs'
        phase_files = []
        for i, row in enumerate(rows):
            target = results / f'original-phase-{i:04d}.bcf'
            if args.edition == '1.1.1':
                command = [binary('phase'), '--input', likelihoods, '--reference', reference, '--map', genetic_map,
                           '--main', '15', '--input-region', row[2], '--output-region', row[3], '--output', target]
            else:
                prefix = assets / f'split-reference-{i:04d}'
                run(f'original-split-reference-{i:04d}', [binary('split_reference'), '--reference', reference,
                    '--map', genetic_map, '--input-region', row[2], '--output-region', row[3], '--output', prefix])
                chromosome, interval = row[2].split(':')
                begin, end = interval.split('-')
                split = Path(str(prefix) + f'_{chromosome}_{begin}_{end}.bin')
                assert split.is_file() and split.stat().st_size > 0
                command = [binary('phase'), '--bam-file', bam, '--reference', split, '--output', target]
            run(f'original-phase-{i:04d}', command)
            assert target.is_file() and target.stat().st_size > 0, 'A zero process exit alone is not a result'
            phase_files.append(target)
        manifest = results / 'ordered-complete-phase-list.txt'
        manifest.write_text(''.join(str(p) + '\n' for p in phase_files), encoding='utf8')
        ligated = results / 'original-ligated.bcf'
        run('original-whole-ligation', [binary('ligate'), '--input', manifest, '--output', ligated])
        final = ligated
        if args.edition == '1.1.1':
            final = results / 'original-sampled.bcf'
            run('original-whole-haplotype-solve', [binary('sample'), '--input', ligated, '--solve', '--output', final])
        run('index-final-original', ['bcftools', 'index', '-f', final])
        final_count = run('whole-original-final-record-count', ['bcftools', 'index', '-n', final])
        run('whole-native-BCF-read', [args.java, '-Xmx1g', '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
            'org.jlinalg.cli.GlimpseBcfProbe', final, results / 'FINAL-NATIVE-BCF-DIAGNOSTIC.json'])
        native = read(results / 'FINAL-NATIVE-BCF-DIAGNOSTIC.json')
        assert native['records'] == int(final_count.read_text()) and native['samples'] == ['NA12878']
        assert all(pin(assets / name) == value for name, value in original_inputs.items()), 'Whole original input changed'
        run('recheck-original-runtime', [args.java, '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
            'org.jlinalg.cli.GlimpseRuntimeProbe', args.binding, args.edition, root / 'runtime-after', 'verify'])
        write(root / 'COMPLETED.json', dict(schema_version=1, status='COMPLETE_ORIGINAL_GLIMPSE_TUTORIAL_BASELINE_ONLY',
            edition=args.edition, source_commit=profile['source_commit'], actual_native_jar=expected_jar,
            original_inputs=original_inputs, reference_preparation='Exact source tutorial norm -m -any, biallelic SNP restriction and NA12878/NA12891/NA12892 exclusion; all retained reference samples/variants used',
            reference_samples=len(sample_list.read_text().splitlines()), reference_sample_list_pin=pin(sample_list),
            reference_variants=int(reference_count.read_text()), complete_chunks=len(rows),
            original_phase_commands=len(phase_files), final_BCF=native, commands=commands,
            preprocessing_bcftools_version=version.read_text(), original_binaries_patched=False,
            extra_read_or_genomic_subsets=False, author_recipe_reproduced=False,
            omicsmatic_imputation_adapter_qualified=False, catalog_credit=0, whole_goal_complete=False))
        with (root / 'WARNINGS.md').open('a', encoding='utf8') as stream:
            stream.write('\nCOMPLETE ORIGINAL SOFTWARE BASELINE ONLY. No qualified OmicsMatic imputation result or biological accuracy claim.\n')
        print(json.dumps(dict(status='COMPLETE_ORIGINAL_GLIMPSE_TUTORIAL_BASELINE_ONLY', edition=args.edition,
                              chunks=len(rows), final_variants=native['records'], catalog_credit=0)))
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        write(root / 'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2_ORIGINAL_BASELINE_INCOMPLETE', cause=repr(error),
            complete_cohort=False, commands=commands, omicsmatic_imputation_adapter_qualified=False, catalog_credit=0))
        with (root / 'WARNINGS.md').open('a', encoding='utf8') as stream:
            stream.write('\n' + ('SKIP3 - DEPENDENT ANALYSIS SKIPPED: ' if code == 3 else 'FAIL2 - NO COMPLETE BASELINE: ') + repr(error) + '\n')
        print(repr(error) + '\n' + ACTION, file=sys.stderr)
        sys.exit(code)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['binding', 'out', 'jar', 'java', 'probe-classes', 'qualification']:
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--edition', required=True, choices=['1.1.1', '2.0.1'])
    main(parser.parse_args())
