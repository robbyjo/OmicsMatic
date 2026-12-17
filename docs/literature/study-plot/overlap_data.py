"""Verify the released R030 UpSet membership data and a distinct P013 count table.

Only aggregate inputs are consumed. The output is a UTF-8 TSV with an opaque
row key and binary columns. Keys in intersections follow the TSV column order.
Run prepare(source, output) or prepare_p013(source, output, sheet=...).
No network access or third-party dependencies are required.
"""

from collections import Counter
import hashlib
from io import BytesIO
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile


RELEASE = ('https://raw.githubusercontent.com/LoosTeam/Hemerich_BMI_gene_prioritization/'
           'b2e7d742d8df70385c1599ba79f0a0e7066bfed1/UpSet_plot/')
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/'
R030 = {
    'R030_venn_result7408.txt': (
        RELEASE + 'venn_result7408.txt',
        'ae68efcc136a4bddcf86b754055fc21677b1b7734618a6292853d03e416e1c3c'),
    'R030_UpSet_BMI.R': (
        RELEASE + 'UpSet_BMI.R',
        '71d385ea8a14d4fe4a36a9715e436da6fcaaab805c53cf8b39cb55b471f63526'),
    'R030_mmc2.xlsx': (
        PMC + 'PMC11179420.1/mmc2.xlsx',
        '277ff7c2617681808cbdea014c4879f479b06509b9e8353c99877c16d1d308ec'),
}
P013 = {
    'P013_41586_2024_8333_MOESM4_ESM.xlsx': (
        PMC + 'PMC11798873.1/41586_2024_8333_MOESM4_ESM.xlsx',
        'b45133366161c299bf0b1e8aceb4ac084f567fb64c883a778dcbcdb78e322d8f'),
}

# Article Table 1, using the method abbreviations from the plot data.
METHODS = {'MAGMA': 2231, 'Nearest': 547, 'PoPS': 486, 'DEPICT': 252,
           'MSC': 235, 'TWAS': 160, 'SMR': 65, 'FINEMAP': 51}


def _inputs(source, pins):
    files, metadata = {}, []
    for name, (url, digest) in pins.items():
        raw = (Path(source) / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f'Unexpected SHA-256 for {name}. Restore the original bytes from {url}')
        files[name] = raw
        metadata.append(dict(path=name, url=url, sha256=digest, bytes=len(raw)))
    return files, metadata


def _sheet(raw, name):
    """The two pinned Excel exports both use workbook order for sheetN.xml."""
    with ZipFile(BytesIO(raw)) as book:
        info = ET.fromstring(book.read('xl/workbook.xml'))
        names = [e.attrib['name'] for e in info.findall('.//{*}sheet')]
        if name not in names:
            raise ValueError(f'Unknown sheet {name!r}. Expected one of {names}')
        return ET.fromstring(book.read(f'xl/worksheets/sheet{names.index(name) + 1}.xml'))


def _summary(sets, frequencies):
    totals = {name: 0 for name in sets}
    degrees = Counter()
    for mask, count in frequencies.items():
        if len(mask) != len(sets) or set(mask) - {'0', '1'} or '1' not in mask or count <= 0:
            raise ValueError('Invalid membership or count')
        degrees[mask.count('1')] += count
        for name, flag in zip(sets, mask):
            if flag == '1':
                totals[name] += count
    return dict(rows=sum(frequencies.values()), sets=list(sets), set_sizes=totals,
                n_intersections=len(frequencies), intersections=dict(sorted(frequencies.items())),
                degree_counts={str(k): v for k, v in sorted(degrees.items())})


def _write(output, paper, columns, masks):
    # Source row numbers remain opaque. Never recode source identifiers or
    # invent biological identities when expanding frequencies from a table.
    with Path(output).open('w', encoding='utf-8', newline='\n') as dst:
        dst.write('id\t' + '\t'.join(columns) + '\n')
        for i, mask in enumerate(masks, 1):
            dst.write(f'{paper}_{i:06d}\t' + '\t'.join(mask) + '\n')


def prepare(source, output):
    """R030 Figure 1. One row per record from the authors' released plot file."""
    data, metadata = _inputs(source, R030)
    lines = data['R030_venn_result7408.txt'].splitlines()
    if lines[0].split(b'\t')[:2] != [b'Genes', b'Tools']:
        raise ValueError('Unexpected R030 header')
    ids, masks = set(), []
    for number, line in enumerate(lines[1:], 2):
        # Check unique IDs byte-for-byte. One label ends in a non-UTF-8 byte.
        label, text, *padding = line.split(b'\t')
        calls = text.decode('ascii').split(' ')
        if (not label or label in ids or any(padding) or
                len(calls) != len(set(calls)) or set(calls) - METHODS.keys()):
            raise ValueError(f'Unexpected R030 membership row {number}')
        ids.add(label)
        masks.append(''.join('1' if k in calls else '0' for k in METHODS))

    result = _summary(METHODS, Counter(masks))
    if (result['rows'] != 2778 or result['set_sizes'] != METHODS or
            result['degree_counts'] != {'1': 2048, '2': 383, '3': 222, '4': 84, '5': 35, '6': 6}):
        raise ValueError('R030 membership totals disagree with the release')

    # Independently compare only the published counts in Table S9, column C.
    # Its labels and rows differ from the plotting file. Do not join them.
    sheet = _sheet(data['R030_mmc2.xlsx'], 'Table S9')
    values = [int(c.findtext('{*}v')) for c in sheet.findall('.//{*}c')
              if c.attrib['r'].startswith('C') and c.attrib['r'][1:].isdigit()
              and int(c.attrib['r'][1:]) >= 12 and c.find('{*}v') is not None]
    s9 = Counter(values)
    if s9 != {1: 2047, 2: 383, 3: 222, 4: 84, 5: 35, 6: 6}:
        raise ValueError('Unexpected R030 Table S9 degree counts')

    _write(output, 'R030', METHODS, masks)
    return dict(result, paper='R030', article='https://doi.org/10.1016/j.ajhg.2024.04.016',
                sources=metadata, figure='Figure 1', published_loci=536, published_union=2778,
                published_table_1=dict(METHODS), table_s9_rows=len(values),
                table_s9_degree_counts={str(k): v for k, v in sorted(s9.items())},
                caveats=[
                    'The 536 loci are study context. Each row represents one gene.',
                    'The article credits UpSetR. The released script loads UpSetR but draws the '
                    'plot with ggplot2 and ggupset scale_x_upset(reverse=TRUE, order_by="degree"). '
                    'Compare exact intersection sizes by membership, independently of plot order.',
                    'Table S9 has 2,777 rows and 2,047 singletons. The figure input has 2,778 '
                    'rows and 2,048 singletons. The released plotting file is used as supplied.',
                    'Opaque ordinal IDs preserve source row order. Original labels were checked as bytes '
                    'because one label ends in byte 0xCA. Only the ASCII Tools field determines memberships.'
                ])


def prepare_p013(source, output, sheet='BSGM48hr_open'):
    """P013 Supplementary Table 1, one sheet at a time. This is a separate count check."""
    data, metadata = _inputs(source, P013)
    raw = next(iter(data.values()))
    with ZipFile(BytesIO(raw)) as book:
        text = ET.fromstring(book.read('xl/sharedStrings.xml'))
        strings = [''.join(s.itertext()) for s in text.findall('{*}si')]
    records = []
    for row in _sheet(raw, sheet).findall('.//{*}row'):
        values = []
        for c in row.findall('{*}c'):
            value = int(c.findtext('{*}v'))
            values.append(strings[value] if c.get('t') == 's' else value)
        records.append(values)
    if records[0] != ['number of nucleosomes', 'TF combination']:
        raise ValueError('Unexpected P013 count table')
    columns = list(sheet.split('48hr')[0])
    frequencies = {}
    for count, combination in records[1:]:
        mask = ''.join('1' if s in combination else '0' for s in columns)
        if mask in frequencies or mask.count('1') != len(combination):
            raise ValueError('Unexpected P013 combination label')
        frequencies[mask] = count
    if len(frequencies) != 2**len(columns) - 1:
        raise ValueError('Expected all nonempty combinations in P013')
    result = _summary(columns, frequencies)
    expanded = (mask for mask, count in frequencies.items() for _ in range(count))
    _write(output, 'P013', columns, expanded)
    return dict(result, paper='P013', article='https://doi.org/10.1038/s41586-024-08333-9',
                sources=metadata, table='Supplementary Table 1', sheet=sheet,
                caveats=[
                    'The paper describes UpSetR for differentially expressed gene overlaps. '
                    'Supplementary Table 1 reports a different set of combination counts. '
                    'This is an independent numerical check and cannot validate the original DEG plots.',
                    'Each combination is treated as an exclusive bin within this sheet. Expanded '
                    'IDs are anonymous counter positions only. Original identities are unavailable.'
                ])
