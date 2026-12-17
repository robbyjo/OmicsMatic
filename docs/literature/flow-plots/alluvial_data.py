"""Prepare public aggregate cross-tabulations for a numerical alluvial plot check.

prepare(source, output) uses the Type and Match fields of P086 Table 4.
prepare_p165(source, output) gives a separate shared-label tally, with no
inference of figure correlations. Neither function fetches network resources.
All inputs are pinned byte-for-byte and read with the Python standard library.
"""

from collections import Counter, defaultdict
import hashlib
from io import BytesIO
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile
import zlib


PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/'
TABLE_086 = 'P086_41588_2025_2419_MOESM2_ESM.xlsx'
PAPER_086 = 'P086_PMC12807868.1.pdf'
TABLE_165 = 'P165_41588_2026_2673_MOESM4_ESM.xlsx'
P086 = {
    TABLE_086: (
        PMC + 'PMC12807868.1/41588_2025_2419_MOESM2_ESM.xlsx',
        'e96cba6235e2afda8e2c27d86c48cec7cde768859dcc378dde29299ae056595a'),
    PAPER_086: (
        PMC + 'PMC12807868.1/PMC12807868.1.pdf',
        'b00fac25957a909d9b35da6fd864011c52014d20f88b2827b134a1bc7dab40e4'),
}
P165 = {
    TABLE_165: (
        PMC + 'PMC13447109.1/41588_2026_2673_MOESM4_ESM.xlsx',
        '17d231345e14383942b464c205648a05aa6922e72dc7aaacd981ecaeb8d91860')
}


def _read(source, pins):
    data, metadata = {}, []
    for name, (url, digest) in pins.items():
        raw = (Path(source) / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f'Unexpected SHA-256 for {name}. Restore the original bytes from {url}')
        metadata.append(dict(path=name, url=url, sha256=digest, bytes=len(raw)))
        data[name] = raw
    return data, metadata


def _values(book, sheet, name, columns):
    """Read just the requested columns of these pinned XML worksheets."""
    info = ET.fromstring(book.read('xl/workbook.xml'))
    if info.findall('.//{*}sheet')[sheet - 1].get('name') != name:
        raise ValueError(f'Unexpected worksheet in position {sheet}')
    shared = ET.fromstring(book.read('xl/sharedStrings.xml'))
    strings = [''.join(s.itertext()) for s in shared.findall('{*}si')]
    with book.open(f'xl/worksheets/sheet{sheet}.xml') as stream:
        previous = 0
        for _, row in ET.iterparse(stream):
            if not row.tag.endswith('}row'):
                continue
            # Include gaps in Excel's sparse row numbering in the missing-row audit.
            current = int(row.attrib['r'])
            for _ in range(previous + 1, current):
                yield (None,) * len(columns)
            previous = current
            cells = {}
            for cell in row:
                col = cell.get('r', '').rstrip('0123456789')
                if col in columns:
                    value = cell.findtext('{*}v')
                    if value is not None:
                        cells[col] = strings[int(value)] if cell.get('t') == 's' else int(value)
            yield tuple(cells.get(c) for c in columns)
            row.clear()


def _emit(output, paper, stages, counts):
    if not counts:
        raise ValueError('No nonempty paths')
    margins = {s: Counter() for s in stages}
    records = ['\t'.join(('id', 'weight', *stages))]
    for number, (path, weight) in enumerate(sorted(counts.items()), 1):
        if len(path) != len(stages) or not isinstance(weight, int) or weight <= 0:
            raise ValueError('Invalid path or weight')
        for stage, label in zip(stages, path):
            if not label or any(c in label for c in '\t\r\n'):
                raise ValueError('Invalid stage label')
            margins[stage][label] += weight
        records.append('\t'.join((f'{paper}_{number:04d}', str(weight), *path)))
    payload = ('\n'.join(records) + '\n').encode('utf-8')
    Path(output).write_bytes(payload)
    return dict(rows=len(counts), total_weight=sum(counts.values()), stages=list(stages),
                stage_totals={k: dict(v) for k, v in margins.items()},
                tsv_sha256=hashlib.sha256(payload).hexdigest())


def _panel_geometry(pdf):
    """Measure the visible axis blocks in the pinned P086 PDF, without estimating weights."""
    # Figure 3 on journal page 148, object 1365. The ribbons are a raster layer.
    # Only the filled rectangles on top of it are read. This is specific to the
    # exact, digest-checked PMC edition of the PDF.
    marker = b'\r1365 0 obj\r<</Filter/FlateDecode/Length 73837>>stream\r\n'
    start = pdf.index(marker) + len(marker)
    commands = zlib.decompress(pdf[start:start + 73837])
    boxes = re.findall(rb'^([0-9.]+) ([0-9.]+) ([0-9.]+) ([0-9.]+) re\nf\*$', commands, re.M)
    left = [(float(y), float(h)) for x, y, w, h in boxes if w == b'50.341999053']
    right = [(float(y), float(h)) for x, y, w, h in boxes if w == b'50.3370018']
    if len(left) != 24 or len(right) != 4:
        raise ValueError('Unexpected P086 panel geometry')
    # PDF coordinates rise from bottom to top. A later rectangle slightly
    # overlaps the first. Measure spans between successive visible boundaries.
    boundaries = [y for y, _ in right] + [sum(right[-1])]
    height = boundaries[-1] - boundaries[0]
    fractions = [(y2 - y1) / height for y1, y2 in zip(boundaries, boundaries[1:])]
    return dict(type_blocks=len(left),
                visible_match_fractions=dict(zip(('None', 'RF', 'UMAP', 'Both'), fractions)),
                measurement='PDF page 148, object 1365, Figure 3f axis rectangles. '
                            'Fractions describe drawn heights only. No flow counts inferred.')


def prepare(source, output):
    """P086. Count the published Type × Match records, retaining every Table 4 row."""
    data, metadata = _read(source, P086)
    with ZipFile(BytesIO(data[TABLE_086])) as book:
        rows = _values(book, 4, 'ST4_Human_Mouse_Matching', ('A', 'C', 'J'))
        if next(rows) != ('ID in Oncoplot', 'Type', 'Match'):
            raise ValueError('Unexpected P086 Table 4 header')
        ids, counts = set(), Counter()
        labels = {'Yes': 'Both', 'No': 'None', 'UMAP': 'UMAP', 'RF': 'RF'}
        for index, category, match in rows:
            if index in ids or not category or match not in labels:
                raise ValueError('Invalid P086 Table 4 record')
            ids.add(index)
            counts[category, labels[match]] += 1
    if ids != set(range(1, 108)) or len(counts) != 38:
        raise ValueError('Unexpected P086 Table 4 coverage')
    totals = Counter()
    for (_, match), n in counts.items():
        totals[match] += n
    if totals != {'Both': 21, 'UMAP': 13, 'RF': 9, 'None': 64}:
        raise ValueError('Unexpected P086 match counts')
    geometry = _panel_geometry(data[PAPER_086])
    result = _emit(output, 'P086', ('Type', 'Match'), counts)
    return dict(result, paper='P086', article='https://doi.org/10.1038/s41588-025-02419-4',
                sources=metadata, source_rows=len(ids), reference='Supplementary Table 4, columns C and J',
                figure='Figure 3f', figure_geometry=geometry, match_labels=labels,
                caveats=[
                    'Each oncoplot ID contributes one unit. Only the published category and '
                    'match fields enter the weights. Yes and No use the displayed labels Both and None.',
                    'Table 4 contains 107 IDs and 25 type labels. Figure 3f has 24 visible type '
                    'rectangles and different right-axis proportions. The article describes 106 '
                    'models overall. No records were dropped or regrouped to force a match.',
                    'This check reproduces the table cross-tabulation. Exact figure weights, '
                    'drawing order and plotting code are unavailable.'
                ])


prepare_p086 = prepare


def _cluster_sets(book, sheet, columns, header):
    rows = _values(book, sheet, f'Supp. Table {sheet}', columns)
    if next(rows) != header:
        raise ValueError(f'Unexpected P165 Table {sheet} header')
    memberships = defaultdict(set)
    audit = Counter()
    for label, cluster in rows:
        audit['rows'] += 1
        if label is None and cluster is None:
            audit['missing_both_fields'] += 1
        elif not isinstance(label, str):
            audit['nontext_labels'] += 1
        elif not label or not isinstance(cluster, int):
            raise ValueError(f'Invalid P165 Table {sheet} membership')
        elif cluster in memberships[label]:
            audit['duplicate_membership'] += 1
        else:
            memberships[label].add(cluster)
            audit['memberships'] += 1
    audit['distinct_text_labels'] = len(memberships)
    return memberships, dict(audit)


def prepare_p165(source, output):
    """P165 independent count benchmark. No expression data or inferred correlations."""
    data, metadata = _read(source, P165)
    with ZipFile(BytesIO(data[TABLE_165])) as book:
        old, first = _cluster_sets(book, 1, ('A', 'G'), ('Gene', 'Cluster'))
        new, third = _cluster_sets(book, 3, ('G', 'F'), ('gene', 'cluster'))
    common = old.keys() & new.keys()
    counts = Counter((f'Old_{i:02d}', f'New_{j:02d}')
                     for label in common for i in old[label] for j in new[label])
    if (len(common), len(counts), sum(counts.values())) != (2750, 304, 114846):
        raise ValueError('Unexpected P165 overlap counts')
    result = _emit(output, 'P165', ('Old_cluster', 'New_cluster'), counts)
    return dict(result, paper='P165', article='https://doi.org/10.1038/s41588-026-02673-0',
                sources=metadata, reference='Supplementary Tables 1 and 3, label and cluster columns',
                table_1=first, table_3=third, shared_text_labels=len(common),
                caveats=[
                    'Extended Data Figure 5d uses Spearman coefficients. These tables omit '
                    'those weights. This independent count example cannot validate that figure.',
                    'A path counts identical text labels shared by two clusters. A label can '
                    'participate in several distinct paths. The weight sum counts memberships '
                    'across pairs. No ranking, significance filtering or matching threshold was applied.',
                    'Nontext label cells and rows lacking both requested fields are counted '
                    'separately and excluded. No label conversion or missing cluster was inferred.'
                ])
