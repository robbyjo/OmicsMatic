# SPDX-License-Identifier: GPL-3.0-or-later
"""Produce interleaved artificial probes, including repeated genes and tied lead P values."""
from pathlib import Path
from math import erfc, sqrt
import sys

COLUMNS = 'SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b se p freq2 beta2 se2 p2 N2 minorAF'


def generate(filename):
    with Path(filename).open('x', encoding='utf-8', newline='\n') as f:
        print(*COLUMNS.split(), sep='\t', file=f)
        for j in range(48):
            for k in range(6):
                z = (9, 8, 6, 0, 3.4, 0)[k] if j == 4 else ((j * 7 + 3 * k) % 20 - 10) / 5
                y = (8, 9, 4, 0, 0, 9)[k] if j == (17 if k == 1 else 4) else ((j * 3 + k) % 18 - 7) / 5
                pr = erfc(abs(z) / sqrt(2))
                pt = erfc(abs(y) / sqrt(2))
                if k == 3 and j in (1, 2):
                    pr = pt = 0.001
                a, b = 0.06 + j % 6 / 100, 0.011 + j % 7 / 1000
                row = [f'rs{j+1}', 2, 80001+j*37, 'G', 'A', (j+1)/51,
                       f'probe{k+1}', 2, 80000+10*k, f'GENE{k//2}', '+',
                       a*z, a, pr, 0.49, b*y, b, pt, 41000+k*2500+j*71, 0.1]
                print(*row, file=f, sep='\t')


if __name__ == '__main__':
    generate(sys.argv[1])
