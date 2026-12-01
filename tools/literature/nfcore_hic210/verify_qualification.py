"""Check saved control claims and frozen sources; never rerun original fits."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[3]
PATH = ROOT / 'docs/literature/nfcore-hic210-current-validation/QUALIFICATION.json'


def require(value, message):
    if not value: raise ValueError(message)


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def verify():
    q = json.loads(PATH.read_bytes())
    require(q['status'] == 'PASS_TWO_COMPLETE_ORIGINAL_HIC_CONTROLS_AND_NATIVE_SAVED_REPLAY', 'Scope/status differs')
    require(q['new_catalog_family_credit'] == q['new_source_reviews'] == 0
        and not q['whole_nfcore_family_qualified'] and not q['whole_goal_complete'], 'Overstated qualification')
    for name, expected in q['sources'].items():
        path = ROOT / name
        require(path.resolve().is_relative_to(ROOT) and pin(path) == expected, 'Frozen source changed: ' + name)
    source_tree = subprocess.check_output(['git', 'rev-parse', q['source_commit'] + ':src'], cwd=ROOT, text=True).strip()
    require(source_tree == q['producing_src_git_tree'], 'Recorded producing source tree differs')
    require(q['ci']['id'] == 46757425156 and q['ci']['head_sha'] == q['source_commit']
        and q['ci']['conclusion'] == 'success' and len(q['ci']['jobs']) == 2
        and all(j['conclusion'] == 'success' for j in q['ci']['jobs']), 'Producing CI differs')
    require(set(q['cases']) == {'hindiii-regression', 'arima-paper-settings'}, 'Complete controls required')
    totals = Counter()
    for name, case in q['cases'].items():
        result = case['result']; science = result['audit']['scientific']; material = result['audit']['materialization']
        require(case['original_paths_absent_during_final_native_verify'] and case['producer'] == q['producer'], 'Saved replay/producer differs')
        require((science['reference_contigs'], science['reference_bases']) == (236, 11375394), 'Incomplete FASTA')
        require({r['sample']: r['input_read_pairs'] for r in science['samples']} == {'control_dup': 1000000, 'control_single': 500000}, 'Incomplete declared cohort')
        require((material['source_files'], material['source_git_executable_files'], material['source_images'], material['source_aliases'], material['technical_libraries']) == (126, 17, 14, 30, 3), 'Incomplete source/image/library closure')
        require(science['all_source_pairs_and_selected_raw_cooler_pixels_recomputed'] and science['source_missing_weight_markers_preserved']
            and not science['scientific_identifiers_repaired'] and not science['independent_compartment_TAD_or_mcool_numerical_parity_certified'], 'Native audit scope differs')
        expected = (29418, 9011, 20407) if name == 'hindiii-regression' else (59091, 34769, 24322)
        expected_science = json.loads((ROOT / 'examples/nfcore-hic210/request.json').read_bytes())['science']
        if name == 'arima-paper-settings': expected_science.update(digestion='arima', tads_caller='hicexplorer', min_mapq=10)
        require(result['request']['science'] == expected_science, 'Explicit scientific choices differ')
        pixels = {1000: 27361, 2000: 26442} if name == 'hindiii-regression' else {1000: 43031, 2000: 37931}
        missing = {1000: 8814, 2000: 3331} if name == 'hindiii-regression' else {1000: 9275, 2000: 3192}
        for sample in science['samples']:
            require((sample['source_valid_pairs'], sample['source_cis_pairs'], sample['source_trans_pairs']) == expected
                and sample['unique_input_read_ids'] == 500000, 'Complete source-pair population differs')
            require({m['bin_size'] for m in sample['matrices']} == {1000, 2000}, 'Selected map resolutions differ')
            for m in sample['matrices']:
                require(m['raw_count_sum'] == expected[0] and m['raw_pixels'] == pixels[m['bin_size']]
                    and m['source_missing_weight_bins'] == missing[m['bin_size']]
                    and m['bins'] == {1000: 11498, 2000: 5820}[m['bin_size']], 'Full raw map/missing-weight population differs')
                totals['raw_pixels'] += m['raw_pixels']; totals['bins'] += m['bins']
        task_count = 79 if name == 'hindiii-regression' else 77
        require(result['original_tasks'] == sum(case['task_process_counts'].values()) == task_count
            and result['trace_statuses'] == {'COMPLETED': task_count} and case['all_trace_rows_exit_zero'], 'Original graph incomplete')
        require(len(case['commands']) == 12 and all(c['exit'] == c['expected_exit'] == 0 for c in case['commands']), 'Original command/replay failed')
        require(sum(s['tests'] for s in case['tests']) == 26
            and all(s['failures'] == s['errors'] == s['skipped'] == 0 for s in case['tests']), 'Native tests incomplete')
        require(len(case['prerequisites']['image-report']['images']) == 14, 'Original image preparation incomplete')
        require(result['completion']['status'] == 'complete-original-hic-selected-scientific-contracts'
            and not result['whole_paper_reproduced'] and not result['independent_all_fit_numerical_parity_claimed'], 'Overstated result')
        totals['original_tasks'] += task_count; totals['input_pairs'] += result['complete_input_pairs']
    require(dict(totals) == q['totals'] == dict(raw_pixels=269530, bins=69272, original_tasks=156, input_pairs=3000000), 'Complete control totals differ')
    print('PASS: two complete original Hi-C controls; 156 tasks, 269530 raw pixels; frozen sources and scoped claims consistent. No original fits rerun; no new family credit.')


if __name__ == '__main__': verify()
