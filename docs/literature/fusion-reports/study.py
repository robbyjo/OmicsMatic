"""Audit R006 Supplementary Table 4 as both physical lists and displayed blocks.

The caller verifies the workbook digest. Only anonymous display labels and
original Tools strings go into the temporary tables. These are worksheet units,
not patient identifiers or evidence of independent clinical events.
"""
from collections import Counter, defaultdict
from contextlib import closing
import csv
from io import BytesIO
from itertools import combinations
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook


NAMES = {
    'arriba': 'Arriba', 'cicero': 'CICERO', 'fusionCatcher': 'FusionCatcher',
    'fusionMap': 'FusionMap', 'jaffa': 'JAFFA', 'mapSplice': 'MapSplice',
    'starFusion': 'STAR-Fusion',
}
CALLERS = sorted(NAMES.values())


def _tokens(raw):
    # Split each Tools cell independently. F59 ends in a complete caller
    # without a comma and F60 starts a separate complete caller.
    return [NAMES[t] for t in raw.removesuffix(',').split(',')]


def _sheet(payload):
    # Read merge metadata independently of openpyxl's merged-cell expansion.
    with ZipFile(BytesIO(payload)) as archive:
        xml = ET.fromstring(archive.read('xl/worksheets/sheet4.xml'))
    assert xml.find('{*}dimension').get('ref') == 'A1:F82'
    merges = defaultdict(set)
    for node in xml.findall('{*}mergeCells/{*}mergeCell'):
        match = re.fullmatch(r'([A-E])(\d+):\1(\d+)', node.get('ref'))
        assert match
        col, first, last = match.groups()
        assert int(last) == int(first) + 1
        merges[col].add(int(first))
    starts = merges['A']
    later = {i+1 for i in starts}
    assert len(starts) == 31 and starts.isdisjoint(later)
    assert all(merges[col] == starts for col in 'ABCDE')
    assert starts | later <= set(range(3, 83))
    for row in xml.findall('{*}sheetData/{*}row')[2:]:
        i = int(row.get('r'))
        cells = row.findall('{*}c')
        assert [c.get('r') for c in cells] == [f'{k}{i}' for k in 'ABCDEF']
        assert all((c.find('{*}v') is None) == (i in later) for c in cells[:5])
        assert cells[5].get('s') == ('30' if i in starts else '28')
        assert (row.get('thickBot') == '1') == (i not in starts)

    with closing(load_workbook(BytesIO(payload), read_only=True, data_only=True)) as book:
        sheet = book.worksheets[3]
        assert sheet.title == 'supp table 4'
        assert sheet['A1'].value.startswith('Supplementary Table 4. Gene fusions')
        headers, = sheet.iter_rows(min_row=2, max_row=2, values_only=True)
        assert headers == ('Ordered Fusion', 'Chr1', 'Break1', 'Chr2', 'Break2', 'Tools')
        # No footnote or blank footer is part of the pinned worksheet.
        # A new footer, unknown labels, gaps, or shifted headers fail closed.
        cells = {}
        distinct = set()
        for i, row in enumerate(sheet.iter_rows(min_row=3, values_only=True), 3):
            if i in later:
                assert all(v is None for v in row[:5])
            else:
                assert all(v is not None for v in row[:5])
                distinct.add(row[:5])
            raw = row[5]
            assert isinstance(raw, str) and _tokens(raw)
            cells[i] = raw
    assert set(cells) == set(range(3, 83)) and len(distinct) == 34
    assert {i for i, raw in cells.items() if raw.endswith(',')} == starts - {59}
    assert 59 in starts and cells[59].endswith('fusionCatcher') and cells[60] == 'cicero'
    assert all(set(_tokens(cells[i])).isdisjoint(_tokens(cells[i+1])) for i in starts)

    grouped = [(text, cells[i+1]) if i in starts else (text,)
               for i, text in cells.items() if i not in later]
    return grouped, [(text,) for text in cells.values()]


def _check(path, columns, expected):
    with path.open(encoding='utf-8', newline='') as stream:
        rows = csv.reader(stream, delimiter='\t')
        assert next(rows) == columns.split(), path.name
        assert Counter(map(tuple, rows)) == Counter(tuple(map(str, r)) for r in expected), path.name


def _compare(blocks, path, run):
    events = {}
    members = {}
    support = {name: set() for name in CALLERS}
    with path.open('x', encoding='utf-8', newline='') as stream:
        out = csv.writer(stream, delimiter='\t', lineterminator='\n')
        out.writerow(('event', 'tools'))
        for n, lines in enumerate(blocks, 1):
            event = f'block{n:03d}'
            members[event] = counts = Counter()
            for i, raw in enumerate(lines):
                out.writerow(('' if i else event, raw))
                counts.update(_tokens(raw))
            for name in counts:
                support[name].add(event)
            events[event] = (event, len(lines), counts.total(), len(counts), str(len(counts) >= 3).lower())

    dest = run('published', path)
    _check(dest / 'events.tsv', 'event lines observations callers at_least_three', events.values())
    _check(dest / 'members.tsv', 'event caller mentions',
           ((key, name, count) for key, names in members.items() for name, count in names.items()))
    pairs = [(a, b, len(support[a] & support[b]), len(support[a] | support[b]))
             for a, b in combinations(CALLERS, 2)]
    _check(dest / 'pairs.tsv', 'first second both either', pairs)

    histogram = Counter(map(len, members.values()))
    passed = sum(n for k, n in histogram.items() if k >= 3)
    summaries = {}
    for name in CALLERS:
        survivors = sum(len(set(names) - {name}) >= 3 for names in members.values())
        summaries[name] = dict(events=len(support[name]),
                               sole=sum(set(names) == {name} for names in members.values()),
                               at_three_lost=passed-survivors, at_least_three_without=survivors)
    _check(dest / 'callers.tsv', 'caller events sole at_three_lost at_least_three_without',
           ((name, *v.values()) for name, v in summaries.items()))
    return dict(physical_lists=sum(map(len, blocks)), events=len(blocks),
                mentions=sum(c.total() for c in members.values()),
                distinct_members=sum(map(len, members.values())),
                histogram={str(k): histogram[k] for k in sorted(histogram)},
                at_least_three=passed, callers=summaries, pairs_checked=len(pairs))


def study(payload, root, run):
    """Check both interpretations. Treat each explicit display block as one unit."""
    if not __debug__:
        raise RuntimeError('Enable Python assertions for the R006 comparison')
    blocks, cells = _sheet(payload)
    grouped = _compare(blocks, root / 'grouped.tsv', run)
    physical = _compare(cells, root / 'physical.tsv', run)
    assert grouped['histogram'] == {'3': 2, '4': 5, '5': 13, '6': 10, '7': 19}
    assert physical['histogram'] == {'1': 11, '2': 19, '3': 3, '4': 9, '5': 38}
    for result in (grouped, physical):
        assert result['physical_lists'] == 80 and result['mentions'] == result['distinct_members'] == 284
    return dict(**grouped, continuation_lines=31, trailing_commas=30, distinct_display_keys=34,
                merged_columns=5, cell_boundary_without_comma='F59:F60', physical=physical)
