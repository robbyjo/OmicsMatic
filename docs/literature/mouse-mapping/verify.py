"""Check P164 and P113 software results against independently run original utilities."""
import argparse
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1024**2), b''):
            h.update(b)
    return h.hexdigest()


def check(value, reason):
    if not value:
        raise ValueError(reason)


def tsv(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def merged(spans):
    stop = total = 0
    for start, end in sorted(spans):
        total += max(0, end-max(start, stop))
        stop = max(end, stop)
    return total


def placement(a):
    # No re-filtering by estimated identity, and no assignment by record order.
    eligible = {r['query']: r['target'] for r in tsv(a.selection) if r['decision'] == 'TEST'}
    lengths = {r['query']: int(r['gap_start0']) for r in tsv(a.selection) if r['decision'] == 'TEST'}
    check(eligible, 'Missing query selection')
    with a.direct.open() as f:
        records = collections.Counter(line.rstrip('\r\n') for line in f)
    if a.operation == 'mashmap':
        with (a.result/'map.paf').open() as f:
            observed = collections.Counter(line.rstrip('\r\n') for line in f)
        check(records == observed, 'Direct and adapter PAF records differ')
    strata = collections.defaultdict(list)
    for line in records.elements():
        fields = line.split('\t')
        check(fields[0] in eligible, 'Unexpected query')
        strata[(fields[0], fields[5])].append(fields)
    keys = ['block', 'query_span', 'target_span', 'query_union', 'target_union']
    expected = {}
    tops = {key: collections.defaultdict(set) for key in keys}
    for pair, rows in strata.items():
        q = [(int(r[2]), int(r[3])) for r in rows]
        t = [(int(r[7]), int(r[8])) for r in rows]
        b = [int(r[10]) for r in rows]
        counts = [sum(b), sum(y-x for x, y in q), sum(y-x for x, y in t), merged(q), merged(t)]
        expected[pair] = dict(zip((k+'_bp' for k in keys), counts))
        expected[pair].update(records=len(rows), duplicate_records=len(rows)-len(set(map(tuple, rows))),
                              block_span_mismatches=sum(n != max(y-x, w-z)
                                                        for n, (x, y), (z, w) in zip(b, q, t)))
    for key in keys:
        for query in eligible:
            values = {t: s[key+'_bp'] for (q, t), s in expected.items() if q == query}
            if values:
                best = max(values.values())
                tops[key][query] = {t for t, n in values.items() if n == best}
    scores = tsv(a.result/'scores.tsv')
    reported = {(r['query'], r['target']): r for r in scores}
    check(len(scores) == len(reported) and reported.keys() == expected.keys(), 'Pairs differ')
    for pair, values in expected.items():
        for key in keys:
            values['top_'+key] = int(pair[1] in tops[key][pair[0]])
        for key, value in values.items():
            check(int(reported[pair][key]) == value, f'Check {pair} field {key}')
    queries = tsv(a.result/'queries.tsv')
    check(len(queries) == len(eligible) and {r['query'] for r in queries} == eligible.keys(), 'Query set')
    outcomes = collections.Counter()
    for row in queries:
        q = row['query']
        choices = tops['block'][q]
        status = 'UNMAPPED' if not choices else 'UNIQUE' if len(choices) == 1 else 'TIED'
        check(status == row['status'] and len(choices) == int(row['top_count']), 'Incorrect top assignment')
        check(int(row['records']) == sum(len(m) for (x, _), m in strata.items() if q == x), 'Row count')
        pairs = [s for (x, _), s in expected.items() if x == q]
        check(int(row['query_length']) == lengths[q], 'Query length')
        check(int(row['mapped_targets']) == len(pairs), 'Target count')
        check(int(row['best_block_bp']) == max((s['block_bp'] for s in pairs), default=0), 'Best block')
        check(int(row['duplicate_records']) == sum(s['duplicate_records'] for s in pairs), 'Duplicate count')
        outcomes[status] += 1
        if choices == {eligible[q]}:
            outcomes['unique_deposited_target'] += 1
        if any(tops[k][q] != choices for k in keys):
            outcomes['sensitive_to_length_field'] += 1
    return dict(selection_sha256=sha(a.selection), mapped_pairs=len(scores),
                paf_rows=sum(records.values()), queries=len(eligible), outcomes=outcomes,
                scores_sha256=sha(a.result/'scores.tsv'), queries_sha256=sha(a.result/'queries.tsv'),
                canonical_paf_sha256=hashlib.sha256('\n'.join(sorted(records.elements())).encode()).hexdigest())


def alignments(path):
    h = hashlib.sha256()
    n = 0
    with path.open('rb') as f:
        for line in f:
            if line.startswith(b'@'):
                continue
            h.update(line.rstrip(b'\r\n')+b'\n')
            n += 1
    return n, h.hexdigest()


def eu(a):
    # Header command strings differ across directories. Compare all SAM record bytes in order.
    n, original = alignments(a.direct)
    check(n > 0, 'No direct SAM records')
    if a.operation == 'align':
        check((n, original) == alignments(a.result/'aligned.sam'), 'BWA-MEME record mismatch')
    with tempfile.TemporaryDirectory(dir=a.result.parent) as tmp:
        d = Path(tmp)
        filtered, final = d/'qual.bam', d/'final.sam'
        subprocess.run([a.samtools, 'view', '-b', '-q', '10', '-o', filtered, a.direct], check=True)
        above = int(subprocess.check_output([a.samtools, 'view', '-c', filtered]))
        with (d/'masked.bam').open('wb') as out:
            subprocess.run([a.bedtools, 'intersect', '-v', '-a', filtered, '-b', a.mask], stdout=out, check=True)
        subprocess.run([a.samtools, 'view', '-o', final, d/'masked.bam'], check=True)
        kept, comparison = alignments(final)
    check((kept, comparison) == alignments(a.result/'filtered.sam'), 'SAMtools/BEDTools mismatch')
    counts, = tsv(a.result/'counts.tsv')
    expected = dict(input_records=n, retained=kept, masked=above-kept, low_mapq=n-above)
    for key, flag in [('unmapped', 4), ('secondary', 256), ('supplementary', 2048)]:
        expected[key] = int(subprocess.check_output([a.samtools, 'view', '-c', '-f', str(flag), a.direct]))
    check({k: int(v) for k, v in counts.items()} == expected, 'Flag or exclusion totals')
    return dict(input_sam_records_sha256=original, filtered_records_sha256=comparison,
                mask_sha256=sha(a.mask), counts=expected)


def index(a):
    files = {}
    lines = (a.result/'index.tsv').read_text().splitlines()
    check(lines[0].startswith('BWA-MEME\t1.0.4\tmode1\t'), 'Wrong program')
    for row in lines[1:]:
        name, n, digest = row.split('\t')
        check(name.startswith('ref.fa') and '/' not in name and '\\' not in name, 'Index name')
        check(name not in files and (a.result/name).stat().st_size == int(n), 'Index layout')
        check(digest == sha(a.result/name) == sha(a.direct/name), 'Index differs at '+name)
        files[name] = digest
    check(len(files) == 9, 'Incomplete index')
    return dict(identical_files=files)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(required=True)
    for key, fn, extra in [('placement', placement, ['selection']), ('eu', eu, ['mask', 'samtools', 'bedtools']),
                           ('index', index, [])]:
        action = modes.add_parser(key)
        action.set_defaults(fn=fn)
        if key == 'index':
            action.set_defaults(operation='index')
        else:
            options = ['mashmap', 'summarize'] if key == 'placement' else ['align', 'filter']
            action.add_argument('--operation', choices=options, required=True)
        for arg in ['direct', 'result', 'out']+extra:
            action.add_argument('--'+arg, type=Path, required=True)
    args = parser.parse_args()
    os.umask(0o077)
    try:
        status = json.loads((args.result/'analysis-status.json').read_text())
        check(status['exit_code'] == 0 and status['status'] in ('completed', 'NO_RESULT'), 'Analysis failed')
        manifest = (args.result/'manifest.yaml').read_text().splitlines()
        check([s for s in manifest if s.startswith('operation:')] ==
              ['operation: mouse-mapping '+args.operation], 'Unexpected operation in manifest')
        raw = args.operation in ('mashmap', 'align')
        for name, op in [('map.paf', 'mashmap'), ('aligned.sam', 'align')]:
            check((args.result/name).is_file() == (args.operation == op), 'Unexpected or missing '+name)
        result = args.fn(args)
        result.update(operation=args.operation, raw_alignment_compared=raw)
        result['verifier_sha256'] = sha(Path(__file__))
        with args.out.open('x') as out:
            json.dump(result, out, indent=2, sort_keys=True)
            out.write('\n')
    except (FileNotFoundError, PermissionError) as e:
        print('SKIP3. Supply the missing files when allowed or skip this check.', e, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as e:
        print('FAIL2. Check inputs, versions and step logs.', e, file=sys.stderr)
        sys.exit(2)
