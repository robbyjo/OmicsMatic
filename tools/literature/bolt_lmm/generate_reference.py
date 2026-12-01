"""Run complete original BOLT-LMM association controls on synthetic cohorts.

Both historical editions, infinitesimal and Bayesian modes, the default model
selection path, categorical/quantitative covariates, explicit model SNPs,
participant/variant exclusions, plain/gzip dosages and IMPUTE2 probabilities
are exercised. These are software controls, not reproductions of study results.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import statistics
import subprocess
import sys
import time

from prepare_reference_runtime import correct_banner, load_lock, pin, write

SAMPLES = 6144
VARIANTS = 4096
SEED = 20261201


def generate(root):
    root.mkdir()
    rng = random.Random(SEED)
    sparse, dense = [0.0] * SAMPLES, [0.0] * SAMPLES
    selected = {}
    bim = []
    with (root / 'cohort.bed').open('xb') as bed:
        bed.write(bytes([0x6c, 0x1b, 1]))
        for m in range(VARIANTS):
            chrom, local = m // 1024 + 1, m % 1024
            position = 100000 + local * 20000
            freq = 0.1 + 0.4 * rng.random()
            genotypes = [int(rng.random() < freq) + int(rng.random() < freq) for _ in range(SAMPLES)]
            weight = rng.gauss(0, 1) / math.sqrt(2 * freq * (1 - freq))
            if local % 128 == 32:
                for n, genotype in enumerate(genotypes):
                    sparse[n] += weight * (genotype - 2 * freq)
            for n, genotype in enumerate(genotypes):
                dense[n] += weight * (genotype - 2 * freq)
            if local in (32, 33, 320, 321, 640, 641, 960, 961):
                selected[m] = genotypes
            packed = bytearray((SAMPLES + 3) // 4)
            for n, genotype in enumerate(genotypes):
                packed[n >> 2] |= (3, 2, 0)[genotype] << ((n & 3) * 2)
            bed.write(packed)
            bim.append((str(chrom), 'synthetic' + str(m), format(position * 1e-8, '.9g'), str(position), 'A', 'G'))
    (root / 'cohort.bim').write_text(''.join(' '.join(row) + '\n' for row in bim), encoding='ascii', newline='\n')
    (root / 'cohort.fam').write_text(''.join(f'F{n} I{n} 0 0 {n % 2 + 1} -9\n' for n in range(SAMPLES)), encoding='ascii', newline='\n')
    sparse_mean, sparse_sd = statistics.mean(sparse), statistics.stdev(sparse)
    dense_mean, dense_sd = statistics.mean(dense), statistics.stdev(dense)
    pheno = ['FID IID SPARSE DENSE\n']
    covar = ['FID IID BATCH AGE\n']
    for n in range(SAMPLES):
        age = rng.gauss(0, 1)
        batch = n % 3
        sparse_value = (sparse[n] - sparse_mean) / sparse_sd + rng.gauss(0, 1) + 0.3 * age + 0.2 * batch
        dense_value = (dense[n] - dense_mean) / dense_sd + rng.gauss(0, 1)
        pheno.append(f'F{n} I{n} {sparse_value:.15g} {dense_value:.15g}\n')
        covar.append(f'F{n} I{n} B{batch} {age:.15g}\n')
    (root / 'phenotypes.txt').write_text(''.join(pheno), encoding='ascii', newline='\n')
    (root / 'covariates.txt').write_text(''.join(covar), encoding='ascii', newline='\n')
    (root / 'remove.txt').write_text(''.join(f'F{n} I{n}\n' for n in range(16)), encoding='ascii', newline='\n')
    excluded = {m for m in range(VARIANTS) if m % 901 == 0}
    model = {m for m in range(VARIANTS) if m % 4 != 1 and m not in excluded}
    (root / 'exclude.txt').write_text(''.join('synthetic' + str(m) + '\n' for m in sorted(excluded)), encoding='ascii', newline='\n')
    (root / 'model-snps.txt').write_text(''.join('synthetic' + str(m) + '\n' for m in sorted(model)), encoding='ascii', newline='\n')
    # Reverse the imputed-sample order deliberately: the original must join FID/IID.
    order = list(reversed(range(SAMPLES)))
    (root / 'imputed.individuals').write_text(''.join(f'F{n} I{n}\n' for n in order), encoding='ascii', newline='\n')
    dosage = []
    impute = {chrom: [] for chrom in range(1, 5)}
    for m, genotypes in selected.items():
        chrom, identifier, _, position, a1, a0 = bim[m]
        dosage.append(' '.join([identifier, chrom, position, a1, a0] + [str(genotypes[n]) for n in order]) + '\n')
        probabilities = [('0 0 1', '0 1 0', '1 0 0')[genotypes[n]] for n in order]
        impute[int(chrom)].append(' '.join([identifier, identifier, position, a1, a0] + probabilities) + '\n')
    (root / 'dosage.plain').write_text(''.join(dosage[:16]), encoding='ascii', newline='\n')
    with (root / 'dosage.gz').open('xb') as output, gzip.GzipFile(filename='', mode='wb', fileobj=output, mtime=0) as stream:
        stream.write(''.join(dosage[16:]).encode('ascii'))
    for chrom, rows in impute.items():
        with (root / f'impute-chr{chrom}.gz').open('xb') as output, gzip.GzipFile(filename='', mode='wb', fileobj=output, mtime=0) as stream:
            stream.write(''.join(rows).encode('ascii'))
    (root / 'impute-list.txt').write_text(''.join(f'{chrom} {root / ("impute-chr" + str(chrom) + ".gz")}\n' for chrom in impute), encoding='utf8', newline='\n')
    spec = dict(schema_version=1, status='SYNTHETIC_SOFTWARE_CONTROL_INPUTS', seed=SEED, samples=SAMPLES, bed_variants=VARIANTS,
        chromosomes=4, imputed_variants=len(selected), imputed_sample_order='reverse FAM order; original FID/IID join required',
        excluded_bed_variants=['synthetic' + str(m) for m in sorted(excluded)], model_variants=len(model),
        participant_exclusions=16, effect_allele='BIM allele1; PLINK bed 00 denotes2 copies',
        traits=['SPARSE', 'DENSE'], phenotype_preparation='Synthetic additive genetic signal plus independent noise; no author transformations claimed',
        actual_study_data_used=False, author_recipe_reproduced=False, whole_goal_complete=False)
    write(root / 'INPUTS.json', spec)
    return spec


def read_table(path):
    raw = path.read_text(encoding='utf8')
    lines = raw.splitlines()
    header = lines[0].split()
    assert len(header) == len(set(header)), 'Duplicate original table columns'
    rows = []
    for number, line in enumerate(lines[1:], 2):
        fields = line.split()
        assert len(fields) == len(header), (path.name, number, 'Incomplete original record')
        rows.append(dict(zip(header, fields)))
    return header, rows


def audit_tables(folder, expected_bed, require_bayes):
    headers, records = {}, {}
    for name, expected in [('bed.stats', expected_bed), ('dosage.stats', 32), ('impute.stats', 32)]:
        headers[name], records[name] = read_table(folder / name)
        assert len(records[name]) == expected, (name, len(records[name]), expected)
        assert len({r['SNP'] for r in records[name]}) == expected
        assert {'BETA', 'SE', 'CHISQ_BOLT_LMM_INF', 'P_BOLT_LMM_INF'} <= set(headers[name])
        if require_bayes:
            assert {'CHISQ_BOLT_LMM', 'P_BOLT_LMM'} <= set(headers[name])
        for row in records[name]:
            for field in headers[name][1:]:
                if field in ('ALLELE1', 'ALLELE0'):
                    continue
                assert math.isfinite(float(row[field])), (name, row['SNP'], field, row[field])
            assert 0 < float(row['A1FREQ']) < 1 and float(row['SE']) > 0
    # The three formats carry the same genotypes and identities, in a different sample order.
    # Compare complete emitted rows, excluding source-format-specific GENPOS and F_MISS/INFO.
    bed = {r['SNP']: r for r in records['bed.stats']}
    comparisons = 0
    for name in ['dosage.stats', 'impute.stats']:
        for row in records[name]:
            reference = bed[row['SNP']]
            for field in headers[name]:
                if field in ['GENPOS', 'INFO', 'F_MISS']:
                    continue
                assert row[field] == reference[field], (name, row['SNP'], field, row[field], reference[field])
                comparisons += 1
    return dict(rows={k: len(v) for k, v in records.items()}, headers=headers,
        complete_cross_format_equal_cells=comparisons, expected_bayes_columns=require_bayes,
        all_output_rows_audited=True, genotype_format_join='Exact literal numeric/identifier cell comparison; no row sampling')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime-ready', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--lock', type=Path, default=Path(__file__).resolve().parents[3] / 'src/main/resources/org/jlinalg/omics/bolt-lmm-workflow/source-lock.json')
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir()
    try:
        lock = load_lock(args.lock.resolve())
        ready = json.loads(args.runtime_ready.read_bytes())
        edition = ready['edition']
        assert ready['profile'] == lock['profile'] and ready['status'] == 'EXACT_UNMODIFIED_BOLT_LMM_RUNTIME_PREPARED'
        executable = Path(ready['runtime']).resolve()
        assert pin(Path(ready['build'])) == ready['build_identity']
        build = json.loads(Path(ready['build']).read_bytes())
        runtime_files = build['runtime_files']
        assert build['archive'] == lock['archives'][edition] and build['provider'] == ready['provider']
        assert build['source_files'] == lock['editions'][edition]['source_files'] and build['original_files_modified'] is False
        if ready['provider'] == 'prebuilt':
            assert runtime_files == lock['editions'][edition]['runtime_files']
        else:
            assert ready['provider'] == 'gnu-openblas-source' and edition == '2.3.4'
            assert build['source_build']['source_patched'] is False
            for path, wanted in build['source_build']['dynamic_dependencies'].items():
                assert pin(Path(path)) == wanted, 'Dynamic original provider changed: ' + path
        for name, wanted in runtime_files.items():
            assert pin(executable.parent / name) == wanted, name
        inputs = generate(root / 'inputs')
        input_pins = {p.name: pin(p) for p in (root / 'inputs').iterdir() if p.is_file()}
        cases = [('infinitesimal', 'lmmInfOnly', 'DENSE', False, []),
                 ('default-cross-validation', 'lmm', 'SPARSE', True, ['--LDscoresUseChip']),
                 ('forced-fixed-mixture', 'lmmForceNonInf', 'SPARSE', True, ['--LDscoresUseChip', '--pEst=0.01', '--varFrac2Est=0.1']),
                 ('forced-cross-validation', 'lmmForceNonInf', 'SPARSE', False, ['--LDscoresUseChip'])]
        results = []
        for name, mode, trait, adjusted, options in cases:
            folder = root / name
            folder.mkdir()
            data = root / 'inputs'
            command = [str(executable), '--bfile=' + str(data / 'cohort'), '--phenoFile=' + str(data / 'phenotypes.txt'),
                '--phenoCol=' + trait, '--' + mode, '--numThreads=2', '--verboseStats', '--statsFile=bed.stats',
                '--dosageFile=' + str(data / 'dosage.plain'), '--dosageFile=' + str(data / 'dosage.gz'),
                '--dosageFidIidFile=' + str(data / 'imputed.individuals'), '--statsFileDosageSnps=dosage.stats',
                '--impute2FileList=' + str(data / 'impute-list.txt'), '--impute2FidIidFile=' + str(data / 'imputed.individuals'),
                '--statsFileImpute2Snps=impute.stats'] + options
            if adjusted:
                command += ['--covarFile=' + str(data / 'covariates.txt'), '--covarCol=BATCH', '--qCovarCol=AGE',
                            '--remove=' + str(data / 'remove.txt'), '--exclude=' + str(data / 'exclude.txt'),
                            '--modelSnps=' + str(data / 'model-snps.txt')]
            env = {k: v for k, v in os.environ.items() if k not in ['LD_PRELOAD', 'LD_LIBRARY_PATH', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS']}
            env.update(LC_ALL='C', LANG='C', OMP_NUM_THREADS='2', MKL_NUM_THREADS='2', OPENBLAS_NUM_THREADS='1')
            write(folder / 'COMMAND.json', dict(argv=command, analysis_mode=mode, phenotype=trait, adjusted=adjusted))
            start = time.monotonic()
            with (folder / 'stdout.txt').open('xb') as stdout, (folder / 'stderr.txt').open('xb') as stderr:
                process = subprocess.run(command, cwd=folder, env=env, stdout=stdout, stderr=stderr, timeout=900)
            write(folder / 'PROCESS.json', dict(exit=process.returncode, elapsed_seconds=time.monotonic() - start, root_only_timeout_seconds=900))
            assert process.returncode == 0, (name, 'Original process failure; inspect all original traces')
            log = (folder / 'stdout.txt').read_text() + (folder / 'stderr.txt').read_text()
            assert 'Total elapsed time for analysis' in log and correct_banner(log, edition)
            # A successful process can still warn that its numerical iteration did not converge.
            numerical = [line for line in log.splitlines() if any(term in line.lower() for term in
                ['may not have converged', 'iteration limit reached', 'heritability estimate is close', 'error:'])
                or re.search(r'=\s*[+-]?(?:nan|inf)(?![A-Za-z0-9_])', line, re.I)]
            assert not numerical, (name, numerical)
            audited = audit_tables(folder, VARIANTS - len(inputs['excluded_bed_variants']) if adjusted else VARIANTS, mode == 'lmmForceNonInf')
            results.append(dict(name=name, original_mode=mode, trait=trait, covariates_and_filters=adjusted,
                process_exit=process.returncode, **audited,
                output_identities={p.name: pin(p) for p in folder.iterdir() if p.is_file()},
                warnings=[line for line in log.splitlines() if 'WARNING' in line]))
            print(json.dumps(dict(edition=edition, case=name, status='PASS_COMPLETE_ORIGINAL_CONTROL', **audited)), flush=True)
        assert input_pins == {p.name: pin(p) for p in (root / 'inputs').iterdir() if p.is_file()}, 'Inputs changed during complete original controls'
        for name, wanted in runtime_files.items():
            assert pin(executable.parent / name) == wanted
        if ready['provider'] == 'gnu-openblas-source':
            for path, wanted in build['source_build']['dynamic_dependencies'].items():
                assert pin(Path(path)) == wanted, 'Dynamic original provider changed during complete controls: ' + path
        report = dict(schema_version=1, status='PASS_COMPLETE_ORIGINAL_BOLT_LMM_DEVELOPMENT_CONTROLS', edition=edition,
            distribution=lock['archives'][edition], provider=ready['provider'], runtime_files=runtime_files,
            build_identity=ready['build_identity'], input_specification=inputs,
            input_identities=input_pins, cases=results, all_cases_complete=True,
            adapter_implemented=False, runtime_qualified=False, catalog_modified=False, new_family_credit=0,
            actual_study_data_used=False, author_recipe_reproduced=False, whole_goal_complete=False)
        write(root / 'COMPLETED.json', report)
        fixture = dict(schema_version=1, edition=edition, source_report=report,
            cases={row['name']: {name: (root / row['name'] / name).read_text() for name in ['bed.stats', 'dosage.stats', 'impute.stats']} for row in results})
        with (root / 'ORIGINAL-REFERENCE.json.gz').open('xb') as output, gzip.GzipFile(filename='', mode='wb', fileobj=output, mtime=0) as stream:
            stream.write((json.dumps(fixture, separators=(',', ':')) + '\n').encode('utf8'))
        return 0
    except Exception as error:
        write(root / 'FAILURE.json', dict(status='FAIL2', error=str(error), completed_prefix_admitted=False,
            required_action='Inspect every original stdout/stderr trace; correct prerequisites, data or numerical problems and retry NEW paths. No source patch, flag suppression or algorithm fallback.'))
        raise


if __name__ == '__main__':
    sys.exit(main())
