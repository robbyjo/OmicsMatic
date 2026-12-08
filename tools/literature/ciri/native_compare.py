"""Compare all native per-circle counts, ratios, normalizations and supporting fragment IDs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def verify(args, label, anchor, library, no_fsj):
    oracle = args.out / (label + '-source')
    native = args.out / (label + '-java')
    source = [args.python2, str(Path(__file__).with_name('native_oracle.py')), '--circles', str(args.circles),
              '--junction', str(args.junction), '--genome', str(args.genome), '--anchor', str(anchor),
              '--library', str(library), '--out', str(oracle)]
    if no_fsj:
        source.append('--no-fsj')
    subprocess.run(source, env={**os.environ, 'PYTHONHASHSEED': '0'}, check=True)
    command = [args.java, '-jar', str(args.jar), 'ciri', 'quantify', '--circles', str(args.circles),
               '--junction-bam', str(args.junction), '--genome-bam', str(args.genome),
               '--anchor', str(anchor), '--library-type', str(library), '--no-fsj', str(no_fsj).lower(),
               '--out', str(native)]
    subprocess.run(command, check=True)
    expected = json.loads((oracle / 'expected.json').read_text())
    actual = records(native / 'junctions.tsv')
    assert len(actual) == len(expected['circles'])
    assert {row['circ_id'] for row in actual} == set(expected['circles'])
    total_bsj = 0
    total_fsj = 0
    for row in actual:
        entry = expected['circles'][row['circ_id']]
        b, f = int(row['bsj']), int(row['fsj'])
        assert (b, f) == (entry['bsj'], entry['fsj']), (row, entry)
        assert float(row['junction_ratio']) == entry['ratio']
        assert (row['reported'] == 'true') == (b > 0)
        if expected['mapped'] > 0:
            assert float(row['reads_per_million_mapped']) == 2e6 * b / expected['mapped']
        total_bsj += b
        total_fsj += f
    source_ids = {tuple(line.split('\t')) for line in (oracle / 'bsj-ids.tsv').read_text().splitlines()}
    native_ids = {(r['fragment'], r['circ_id']) for r in records(native / 'bsj-fragments.tsv')}
    assert len(native_ids) == total_bsj and source_ids == native_ids
    # SnakeYAML prints these top-level integer fields on their own lines.
    manifest = dict(line.split(': ', 1) for line in (native / 'manifest.yaml').read_text().splitlines()
                    if line and not line[0].isspace() and ': ' in line)
    assert int(manifest['total_reads']) == expected['total'] and int(manifest['mapped_reads']) == expected['mapped']
    assert int(manifest['circular_reads']) == 2 * total_bsj
    return dict(setting=label, anchor=anchor, library_type=library, no_fsj=no_fsj,
                total_reads=expected['total'], mapped_reads=expected['mapped'], positive_evidence_rows=len(actual),
                bsj_positive_rows=sum(r['reported'] == 'true' for r in actual), bsj_fragments=total_bsj,
                fsj_fragments=total_fsj, ambiguous_fsj_mates=int(manifest['mates_overlapping_multiple_fsj_circles']),
                source_output_sha256=sha(oracle / 'expected.json'), verified_output_sha256=sha(native / 'junctions.tsv'),
                fragment_membership_sha256=sha(native / 'bsj-fragments.tsv'))


def main():
    parser = argparse.ArgumentParser()
    for key in ('circles', 'junction', 'genome', 'jar', 'out'):
        parser.add_argument('--' + key, required=True, type=Path)
    parser.add_argument('--python2', required=True)
    parser.add_argument('--java', default='java')
    parser.add_argument('--accession', required=True)
    parser.add_argument('--study-gtf', type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    inputs = {k: sha(getattr(args, k)) for k in ('circles', 'junction', 'genome', 'jar')}
    settings = [('default', 5, 0, False), ('no-fsj', 5, 0, True), ('first-strand', 5, 1, False),
                ('second-strand', 5, 2, False), ('ten-base-anchor', 10, 0, False)]
    results = [verify(args, *case) for case in settings]
    assert results[0]['bsj_fragments'] > 0, 'Measured run needs retained BSJ evidence'
    report = dict(status='PASS', accession=args.accession, upstream='CIRIquant v1.1.3',
                  source_hash_seed=0, input_sha256=inputs, comparisons=results)
    if args.study_gtf:
        import re
        rows = {r['circ_id']: r for r in records(args.out / 'default-java' / 'junctions.tsv') if r['reported'] == 'true'}
        observed = set()
        with args.study_gtf.open() as stream:
            for line in stream:
                if line.startswith('#') or not line.strip():
                    continue
                fields = line.rstrip('\n').split('\t')
                attrs = {k: v.strip('"') for k, v in re.findall(r'(\w+)\s+("[^"]*"|[^;\s]+);', fields[8])}
                cid = attrs['circ_id']
                assert cid not in observed
                observed.add(cid)
                r = rows[cid]
                assert (int(r['bsj']), int(r['fsj'])) == (float(attrs['bsj']), float(attrs['fsj']))
                assert float(format(float(r['junction_ratio']), '.3f')) == float(attrs['junc_ratio'])
                assert float(format(float(r['reads_per_million_mapped']), '.4f')) == float(fields[5])
        assert observed == set(rows)
        report['original_end_to_end_gtf'] = {'matching_rows': len(observed), 'sha256': sha(args.study_gtf)}
    assert inputs == {k: sha(getattr(args, k)) for k in inputs}
    with (args.out / 'comparison.json').open('x') as f:
        json.dump(report, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
