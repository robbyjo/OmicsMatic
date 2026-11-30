"""Actual packaged Java cohort runner against complete unmodified upstream fixtures.

Original fixture bytes are never changed. Deliberately invalid inputs live in
separate negative files and never receive a completed cohort marker.
"""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import pysam


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def write(path, value):
    path.write_bytes((json.dumps(value, indent=2) + '\n').encode())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['binding', 'original-controls', 'jar', 'java', 'out']:
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); root = a.out.absolute(); root.mkdir(mode=0o700)
    binding = json.loads(a.binding.read_bytes()); source = Path(binding['source']) / 'tests/data'
    require(Path(sys.prefix) == Path(binding['python']).parent.parent, 'Use the exact original private interpreter')
    original = a.original_controls / 'inputs'; inputs = root / 'inputs'; inputs.mkdir()
    cases = []; jar_pin = pin(a.jar)

    def copied(name):
        target = inputs / name; target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, target); return target

    pacbio_cram = copied('pacbio/pacbio.cram'); pacbio_crai = copied('pacbio/pacbio.crai')
    pacbio_fasta = copied('pacbio/reference.fasta'); copied('pacbio/reference.fasta.fai')
    pacbio_vcf = copied('pacbio/phased.vcf')
    one_cram = copied('oneread.cram'); one_crai = copied('oneread.crai')
    one_fasta = copied('oneread-ref.fasta'); pysam.faidx(str(one_fasta)); one_vcf = copied('onevariant.vcf')
    unmapped_bam = copied('unmapped.bam'); pysam.index(str(unmapped_bam))
    unmapped_vcf = copied('haplotag.10X.vcf.gz')
    original_pins = {str(x): pin(x) for x in inputs.rglob('*') if x.is_file()}
    original_pins.update({str(x): pin(x) for x in original.rglob('*') if x.is_file()})

    phase_options = dict(mapping_quality=20, internal_downsampling=15, only_snvs=False, ignore_read_groups=False)
    tag_options = dict(ignore_read_groups=False, tag_supplementary=False, ignore_linked_reads=False, linked_read_distance_cutoff=50000)
    process = dict(wall_ms=120000, address_space_bytes=4294967296, cpu_seconds=120, file_bytes=536870912,
        open_files=512, workspace_bytes=1073741824, file_count=1000, processes=16, threads=128,
        sampled_rss_bytes=1073741824, monitor_ms=25)
    limits = dict(wall_ms=600000, tasks=20, alignments=20, input_bytes=536870912, file_bytes=536870912,
        decoded_vcf_bytes=536870912, variants=100000, genotypes=1000000, samples=1000,
        alignment_records=1000000, report_rows=1000000, line_characters=1000000, contigs=10000,
        read_groups=10000, contig_bases=100000000, process=process)

    def task(label, vcf, bam, fasta=None, cram=False, index=None):
        return dict(id=label, variants=str(vcf), reference=None if fasta is None else dict(fasta=str(fasta), fai=str(fasta) + '.fai'),
            alignments=[dict(file=str(bam), index=str(index or Path(str(bam) + '.bai')), format='CRAM' if cram else 'BAM', index_format='CRAI' if cram else 'BAI')],
            phase_options=copy.deepcopy(phase_options), haplotag_options=copy.deepcopy(tag_options))

    positive = task('whole-original-indels', original/'indels.vcf', original/'indels.bam', original/'random0.fasta')
    zero = task('whole-original-no-RG-zero', original/'short-genome/short.vcf', original/'short-genome/short.bam', original/'short-genome/short-ref.fasta')
    one = task('whole-original-one-read-CRAM', one_vcf, one_cram, one_fasta, True, one_crai)
    tagged = task('whole-original-haplotag-no-reference', original/'haplotag_2.vcf.gz', original/'haplotag.bam')
    tagged_cram = task('whole-original-pacbio-CRAM', pacbio_vcf, pacbio_cram, pacbio_fasta, True, pacbio_crai)
    unmapped = task('whole-original-unmapped', unmapped_vcf, unmapped_bam)

    def request(operation, tasks):
        rows = copy.deepcopy(tasks)
        for row in rows:
            if operation == 'PHASE': row['haplotag_options'] = None
            if operation == 'HAPLOTAG': row['phase_options'] = None
        return dict(schema_version=1, runtime_binding=str(a.binding), edition=binding['edition'], operation=operation,
            genotype_policy='TRUST_INPUT_GT', reference_allele_policy='REPORT_AND_PRESERVE', tasks=rows, limits=copy.deepcopy(limits))

    def run(label, request, expected=0, preflight=False):
        file = root / (label + '.request.json'); write(file, request); out = root / (label + '.result')
        command = [str(a.java), '-Xmx1g', '-cp', str(a.jar), 'org.jlinalg.cli.WhatsHapToolsCli', '--request', str(file), '--out', str(out)]
        with (root/(label+'.stdout')).open('xb') as stdout, (root/(label+'.stderr')).open('xb') as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=900)
        write(root/(label+'.command.json'), dict(argv=command, exit_code=result.returncode, expected_exit_code=expected))
        require(result.returncode == expected, 'Actual Java cohort command differs: ' + label)
        if expected == 0:
            complete = json.loads((out/'COMPLETED.json').read_bytes()); reports = json.loads((out/'RESULTS.json').read_bytes())
            require(complete['status'] == 'COMPLETE_ORIGINAL_WHATSHAP_DECLARED_COHORT' and complete['tasks'] == len(request['tasks']), 'Whole declared Java task population differs')
            require(complete['producing_jar']['sha256'] == jar_pin['sha256'], 'Actual cohort producing JAR differs')
            cases.append(dict(case=label, exit_code=0, complete=complete, results=reports)); return reports
        require(not (out/'COMPLETED.json').exists() and (out/'FAILURE.json').exists(), 'Failed/skipped cohort admitted a completed prefix')
        failure = json.loads((out/'FAILURE.json').read_bytes()); require(failure['status'] == ('SKIP3' if expected == 3 else 'FAIL2'), 'Failure admission class differs')
        if preflight: require(not (out/'processes').exists() or not list((out/'processes').iterdir()), 'An external command ran before complete input preflight')
        cases.append(dict(case=label, exit_code=expected, failure=failure, no_external_process_before_preflight=preflight))

    phase = run('phase-whole-three-task-cohort', request('PHASE', [positive, zero, one]))
    require(phase[0]['phased_variants']['phased_heterozygotes'] == 4 and phase[1]['phased_variants']['phased_heterozygotes'] == 0, 'Original positive/zero outcome differs')
    combined = run('phase-and-tag-whole-indels', request('PHASE_AND_HAPLOTAG', [positive]))
    require(combined[0]['tagged_alignments'][0]['records'] == 2 and combined[0]['tagged_alignments'][0]['primary_tagged'] == 2, 'Whole original indel tag population differs')
    haplotag = run('haplotag-whole-three-task-cohort', request('HAPLOTAG', [tagged, tagged_cram, unmapped]))
    require(haplotag[0]['tagged_alignments'][0]['records'] == 20 and haplotag[0]['tagged_alignments'][0]['primary_tagged'] == 20, 'Whole original truth-labelled tag population differs')
    require(haplotag[2]['tagged_alignments'][0]['unmodified_unmapped'] > 0, 'Unmapped source fixture was not exercised')
    bad_index = root/'negative-index.bai'; bad_index.write_bytes(b'invalid')
    negative = request('PHASE', [positive, positive]); negative['tasks'][1]['id'] = 'late-negative-index'; negative['tasks'][1]['alignments'][0]['index'] = str(bad_index)
    run('negative-late-index', negative, 2, True)
    negative = request('PHASE', [positive]); negative['limits']['alignment_records'] = 1
    run('negative-record-capacity', negative, 2, True)
    negative = request('PHASE', [positive, one]); negative['reference_allele_policy'] = 'REQUIRE_MATCH'
    run('negative-late-reference-disagreement', negative, 2, True)
    negative = request('PHASE', [positive]); negative['limits']['process']['wall_ms'] = 1
    run('negative-owned-process-wall', negative, 2)
    negative = request('PHASE', [positive]); negative['edition'] = '2.9'
    run('negative-unqualified-edition', negative, 3, True)
    require(all(pin(Path(name)) == value for name, value in original_pins.items()), 'Original whole fixture/reference inputs changed')
    require(pin(a.jar) == jar_pin, 'Actual producing JAR changed')
    write(root/'COMPLETED.json', dict(status='ACTUAL_JAVA_WHATSHAP_COHORT_CONTROLS_PASSED', edition=binding['edition'],
        actual_producing_jar=jar_pin, positive_cohort_invocations=3, negative_invocations=5,
        whole_original_positive_tasks=7, cases=cases, original_fixture_pins=original_pins,
        original_source_or_package_patches=False, author_recipe_reproduced=False, biological_accuracy_proven=False,
        catalog_credit=0, whole_goal_complete=False))
    print(json.dumps(dict(status='ACTUAL_JAVA_WHATSHAP_COHORT_CONTROLS_PASSED', edition=binding['edition'], positive_invocations=3, negative_invocations=5)))


if __name__ == '__main__':
    main()
