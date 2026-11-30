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
    p.add_argument('--main-dispatch', action='store_true')
    a = p.parse_args(); root = a.out.absolute(); root.mkdir(mode=0o700)
    binding = json.loads(a.binding.read_bytes()); source = Path(binding['source']) / 'tests/data'
    require(Path(sys.prefix) == Path(binding['python']).parent.parent, 'Use the exact original private interpreter')
    original = a.original_controls / 'inputs'; inputs = root / 'inputs'; inputs.mkdir()
    cases = []; jar_pin = pin(a.jar); comparisons = []; source_refusals=[]
    baselines = root/'original-baselines'; baselines.mkdir()

    def original_run(label, arguments, expected=0):
        argv=[binding['python'],'-I','-B','-m','whatshap']+[str(x)for x in arguments]
        environment=dict(PATH=str(Path(binding['python']).parent)+':/usr/bin:/bin',HOME=str(root),TMPDIR=str(root),LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',REF_PATH=str(root/'no-remote-reference'),REF_CACHE=str(root/'no-reference-cache'))
        with (baselines/(label+'.stdout')).open('xb')as stdout,(baselines/(label+'.stderr')).open('xb')as stderr:
            result=subprocess.run(argv,stdout=stdout,stderr=stderr,env=environment,timeout=300)
        write(baselines/(label+'.command.json'),dict(argv=argv,exit_code=result.returncode,expected_exit_code=expected));require(result.returncode==expected,'Genuine original baseline differs from its confirmed source outcome: '+label)

    def vcf_rows(path):
        with pysam.VariantFile(str(path))as file:
            return list(file.header.samples),[str(row)for row in file]

    def compare_vcf(label,expected,actual):
        before,after=vcf_rows(expected),vcf_rows(actual);require(before==after,'Whole original/Java phased VCF data rows differ: '+label)
        witness=json.dumps(before,ensure_ascii=False,separators=(',',':')).encode();comparisons.append(dict(case=label,kind='complete_phased_vcf_sample_and_data_rows',records=len(before[1]),sha256=hashlib.sha256(witness).hexdigest()))

    def bam_rows(path,reference=None):
        with pysam.AlignmentFile(str(path),reference_filename=None if reference is None else str(reference))as file:
            header=file.header.to_dict()
            rows=[(r.query_name,r.flag,r.reference_id,r.reference_start,r.mapping_quality,r.cigarstring,r.next_reference_id,r.next_reference_start,r.template_length,r.query_sequence,tuple(r.query_qualities or[]),sorted((k,repr(v),t)for k,v,t in r.get_tags(with_value_type=True)))for r in file.fetch(until_eof=True)]
            return {k:header.get(k)for k in ['SQ','RG']},rows

    def compare_bam(label,expected,actual):
        before,after=bam_rows(expected),bam_rows(actual);require(before==after,'Whole original/Java tagged BAM SQ/RG/core/all-tag population differs: '+label)
        witness=json.dumps(before,ensure_ascii=False,separators=(',',':')).encode();comparisons.append(dict(case=label,kind='complete_tagged_bam_SQ_RG_core_and_all_aux_fields',records=len(before[1]),sha256=hashlib.sha256(witness).hexdigest()))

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
    copied('haplotag.10X.vcf.gz.tbi')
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
        entry = ['-jar',str(a.jar),'whatshap-tools'] if a.main_dispatch else ['-cp',str(a.jar),'org.jlinalg.cli.WhatsHapToolsCli']
        command = [str(a.java), '-Xmx1g'] + entry + ['--request', str(file), '--out', str(out)]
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

    one_original=baselines/'one-read-phased.vcf'
    original_run('one-read-phase',['phase','--reference',one_fasta,'--output',one_original,one_vcf,one_cram])
    original_pacbio_vcf=baselines/'pacbio-phased.vcf.gz';pysam.tabix_compress(str(pacbio_vcf),str(original_pacbio_vcf),force=False);pysam.tabix_index(str(original_pacbio_vcf),preset='vcf',force=False)
    pacbio_original=baselines/'pacbio-tagged.bam'
    original_cram_refusal=binding['edition']=='2.3'
    original_run('pacbio-tags',['haplotag','--reference',pacbio_fasta,'--output',pacbio_original,original_pacbio_vcf,pacbio_cram],1 if original_cram_refusal else 0)
    if original_cram_refusal:
        stderr=(baselines/'pacbio-tags.stderr').read_text()
        require('Container header CRC32 failure' in stderr and 'truncated file' in stderr,'Confirmed original2.3 CRAM refusal changed; retain and diagnose the discrepancy')
        source_refusals.append(dict(context='whole-original-pacbio-CRAM-haplotag',original_exit_code=1,diagnostic='Container header CRC32 failure; OSError: truncated file',whole_original_alignment=pin(pacbio_cram),original_source_patched=False,automatic_version_substitution=False))
    unmapped_original=baselines/'unmapped-tagged.bam'
    original_run('unmapped-tags',['haplotag','--no-reference','--output',unmapped_original,unmapped_vcf,unmapped_bam])
    phase = run('phase-whole-three-task-cohort', request('PHASE', [positive, zero, one]))
    require(phase[0]['phased_variants']['phased_heterozygotes'] == 4 and phase[1]['phased_variants']['phased_heterozygotes'] == 0, 'Original positive/zero outcome differs')
    require(phase[2]['reference_mismatch_rows']==1,'Whole original one-read reference disagreement was not retained')
    for number,name in [(1,'phased-positive.vcf'),(2,'phased.vcf')]:
        compare_vcf('phase-original-task-'+str(number),a.original_controls/name,root/'phase-whole-three-task-cohort.result'/phase[number-1]['phased_vcf'])
    compare_vcf('phase-original-one-read-CRAM',one_original,root/'phase-whole-three-task-cohort.result'/phase[2]['phased_vcf'])
    combined = run('phase-and-tag-whole-indels', request('PHASE_AND_HAPLOTAG', [positive]))
    require(combined[0]['tagged_alignments'][0]['records'] == 2 and combined[0]['tagged_alignments'][0]['primary_tagged'] == 2, 'Whole original indel tag population differs')
    compare_vcf('combined-original-phase',a.original_controls/'phased-positive.vcf',root/'phase-and-tag-whole-indels.result'/combined[0]['phased_vcf'])
    compare_bam('combined-original-tags',a.original_controls/'tagged-reference.bam',root/'phase-and-tag-whole-indels.result'/combined[0]['tagged_alignments'][0]['bam'])
    tag_tasks=[tagged,unmapped]if original_cram_refusal else[tagged,tagged_cram,unmapped]
    haplotag = run('haplotag-whole-supported-task-cohort', request('HAPLOTAG', tag_tasks))
    require(haplotag[0]['tagged_alignments'][0]['records'] == 20 and haplotag[0]['tagged_alignments'][0]['primary_tagged'] == 20, 'Whole original truth-labelled tag population differs')
    require(haplotag[-1]['tagged_alignments'][0]['unmodified_unmapped'] > 0, 'Unmapped source fixture was not exercised')
    require(haplotag[-1]['input_alignments'][0]['unmapped_records_with_nonstandard_mapping_fields_retained']==1,'Original unmapped mapping annotations were not reported')
    compare_bam('haplotag-original-twenty-reads',a.original_controls/'tagged-original-no-reference.bam',root/'haplotag-whole-supported-task-cohort.result'/haplotag[0]['tagged_alignments'][0]['bam'])
    if not original_cram_refusal:
        require(haplotag[1]['reference_mismatch_rows']==1,'Whole original PacBio reference disagreement was not retained')
        compare_bam('haplotag-original-pacbio-CRAM',pacbio_original,root/'haplotag-whole-supported-task-cohort.result'/haplotag[1]['tagged_alignments'][0]['bam'])
    compare_bam('haplotag-original-unmapped',unmapped_original,root/'haplotag-whole-supported-task-cohort.result'/haplotag[-1]['tagged_alignments'][0]['bam'])
    if original_cram_refusal:
        run('negative-original-confirmed-late-CRAM',request('HAPLOTAG',[tagged,tagged_cram,unmapped]),2)
        failed=root/'negative-original-confirmed-late-CRAM.result'
        diagnostic='\n'.join(x.read_text()for x in(failed/'processes').glob('*/process.stderr'))
        require('Container header CRC32 failure'in diagnostic and'truncated file'in diagnostic,'Packaged adapter did not retain the genuine original2.3 late CRAM refusal')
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
        actual_producing_jar=jar_pin, public_main_dispatch=a.main_dispatch, positive_cohort_invocations=3, negative_invocations=6 if original_cram_refusal else 5,
        whole_original_positive_tasks=4+len(tag_tasks), cases=cases, original_fixture_pins=original_pins,
        complete_original_data_comparisons=comparisons,additional_genuine_original_baseline_commands=3,
        original_source_refusals=source_refusals,
        original_source_or_package_patches=False, author_recipe_reproduced=False, biological_accuracy_proven=False,
        catalog_credit=0, whole_goal_complete=False))
    print(json.dumps(dict(status='ACTUAL_JAVA_WHATSHAP_COHORT_CONTROLS_PASSED', edition=binding['edition'], positive_invocations=3, negative_invocations=6 if original_cram_refusal else 5,original_source_refusals=source_refusals)))


if __name__ == '__main__':
    main()
