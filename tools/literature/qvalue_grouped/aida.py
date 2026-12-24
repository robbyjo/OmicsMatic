# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract finite replication P values by cell type, external source and signal definition."""
import hashlib
import math
from pathlib import Path

FILE = '41588_2024_2019_MOESM6_ESM.xlsx'
URL = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11631754.1/' + FILE
DIGEST = '49b480095873b47799da7a4b34aedb3c83008d55650a1f472dfa1d68e47b6548'


def extract(path: Path):
    import openpyxl

    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Check the AIDA Figure 3 workbook edition')
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        it = book['Source Data 1'].iter_rows(min_row=3, values_only=True)
        header = next(it)
        sources = [i for i, label in enumerate(header) if str(label).endswith('_pval')]
        cell, rank = header.index('Cell type'), header.index('sSNP rank')
        if len(sources) != 5:
            raise ValueError('Unexpected number of replication sources')
        count = primary = 0
        cells = set()
        records = []
        for index, row in enumerate(it, 4):
            count += 1
            primary += row[rank] == 0
            cells.add(row[cell])
            for j in sources:
                p = row[j]
                if p is None or p in ('NA', '.', ''):
                    continue
                p = float(p)
                if not math.isfinite(p):
                    continue
                if not 0 <= p <= 1:
                    raise ValueError(f'Invalid probability at row {index}')
                records.append((row[cell], header[j], 'all_conditional', index, p))
                if row[rank] == 0:
                    records.append((row[cell], header[j], 'lead_only', index, p))
        if (count, primary, len(cells)) != (11577, 9975, 19):
            raise ValueError('Unexpected counts in AIDA figure data')
        return records
    finally:
        book.close()
