#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract the published R021 Figure 6b score matrix, preserving row order and missing cells.

Source: https://pmc-oa-opendata.s3.amazonaws.com/PMC11578895.1/41586_2024_8189_MOESM9_ESM.xls
"""
import argparse
from collections import Counter
import hashlib
import math
import os
from pathlib import Path
import re
import sys


SHA256 = '72df3381f0146979c302bb4808a0d39abbca692a64cf1a95b50df010b47d9691'
SHEET = 'Source Data Figure 6b'
CLUSTERS = [
    'CranialMes', 'FacialMes', 'HHIP+PreOB', 'LEPR+Mes', 'LimbMes', 'MatureOsteocyte',
    'Osteoblast', 'Osteocyte', 'PArchMes', 'Perichondrium', 'SutureMes1', 'SutureMes2',
]
NUMBER = re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?')


def extract(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError('Workbook SHA-256 mismatch. Supply the original R021 Figure 6b .xls file')
    import xlrd
    if xlrd.__version__ != '2.0.2':
        raise ImportError('Use xlrd==2.0.2')

    lines = ['\t'.join(['condition', *CLUSTERS])]
    seen = set()
    kinds = Counter()
    gaps = Counter()
    with xlrd.open_workbook(file_contents=data) as book:
        if book.sheet_names() != [SHEET]:
            raise ValueError('Unexpected workbook sheets')
        sheet = book.sheet_by_index(0)
        if (sheet.nrows, sheet.ncols) != (989, 13) or sheet.row_values(0) != ['', *CLUSTERS]:
            raise ValueError('Unexpected dimensions or cluster labels')
        for i in range(1, sheet.nrows):
            label = sheet.cell_value(i, 0)
            if (not isinstance(label, str) or not re.fullmatch(r'[A-Za-z0-9_]+_(KO|OE)', label)
                    or label in seen):
                raise ValueError(f'Unexpected or duplicate condition in row {i + 1}')
            seen.add(label)
            fields = [label]
            missing = []
            for j in range(1, sheet.ncols):
                cell = sheet.cell(i, j)
                kinds[cell.ctype] += 1
                if cell.ctype == xlrd.XL_CELL_EMPTY:
                    fields.append('NA')
                    missing.append(j)
                elif cell.ctype == xlrd.XL_CELL_NUMBER and math.isfinite(cell.value):
                    fields.append(repr(cell.value))
                elif (cell.ctype == xlrd.XL_CELL_TEXT and NUMBER.fullmatch(cell.value)
                      and math.isfinite(float(cell.value))):
                    # Retain the published precision and notation of text-formatted numbers.
                    fields.append(cell.value)
                else:
                    raise ValueError(f'Invalid score in row {i + 1}, column {j + 1}')
            gaps[tuple(missing)] += 1
            lines.append('\t'.join(fields))
    ko = {s[:-3] for s in seen if s.endswith('_KO')}
    oe = {s[:-3] for s in seen if s.endswith('_OE')}
    if len(ko) != 494 or ko != oe:
        raise ValueError('Expected 494 matching KO and OE identifiers')
    if kinds != {xlrd.XL_CELL_NUMBER: 6660, xlrd.XL_CELL_TEXT: 5044, xlrd.XL_CELL_EMPTY: 152}:
        raise ValueError('Unexpected source cell counts')
    if gaps != {(): 950, (1, 3, 6, 8): 38}:
        raise ValueError('Unexpected missing-score pattern')
    return ('\n'.join(lines) + '\n').encode('utf-8')


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, f'FAIL2. {message}. See --help and correct the options.\n')


def main():
    parser = Parser(description=__doc__)
    parser.add_argument('--workbook', required=True, type=Path, help='Original .xls file')
    parser.add_argument('--out', required=True, type=Path, help='New UTF-8 TSV file')
    args = parser.parse_args()
    try:
        if os.path.lexists(args.out):
            raise FileExistsError(f'Existing output preserved. Choose a new --out path for {args.out}')
        data = extract(args.workbook)
        with args.out.open('xb') as out:
            out.write(data)
    except (ImportError, FileNotFoundError, PermissionError) as error:
        print(f'SKIP3. {error}. Restore the workbook, writable output directory and xlrd==2.0.2 '
              'when permitted or skip this comparison.', file=sys.stderr)
        return 3
    except (OSError, ValueError) as error:
        print(f'FAIL2. {error}. Check the source and choose a new output path.', file=sys.stderr)
        return 2
    print('988 conditions, 12 clusters, 11,704 observed scores and 152 blanks written as NA.')
    print(f'{args.out} SHA-256 {hashlib.sha256(data).hexdigest()}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
