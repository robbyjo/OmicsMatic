"""Check published P036 targeted variants, author notebook plots and the original NanoSeq figure.

The original raster encodes linear bar heights. Assign each of its six source color bands
to exactly 16 ordered channels. Return only aggregate pixel comparisons and cohort counts.
"""
import argparse
import base64
from collections import Counter
from hashlib import sha256
import io
import json
from pathlib import Path
import re

import numpy as np
from openpyxl import load_workbook
from PIL import Image


NOTEBOOK_COLORS = [(9, 82, 157), (5, 7, 8), (203, 26, 29), (203, 202, 203), (161, 207, 100), (237, 200, 197)]
PAPER_COLORS = [(15, 81, 155), (5, 7, 8), (201, 34, 39), (203, 202, 203), (162, 207, 105), (236, 200, 198)]
CHANNELS = [f'{a}[{ref}>{alt}]{b}' for ref in 'CT' for alt in 'ACGT' if ref != alt for a in 'ACGT' for b in 'ACGT']
SAMPLES = {'kidney': 'CRUKP0031_N_KI_1_1', 'blood': 'CRUKP0031_1_BLOOD'}


def cosine(x, y):
    return float(np.dot(x, y) / (np.linalg.norm(x) * np.linalg.norm(y)))


def pixels(img, band_row, top, bottom, left, right, colors, tolerance):
    a = img[:, left:right].astype(np.int16)
    result = []
    for color in colors:
        band = np.flatnonzero(np.all(a[band_row] == color, axis=1))
        if len(band) < 16 or np.any(np.diff(band) != 1):
            raise ValueError('Unexpected source color-band geometry')
        x0, x1 = min(band), max(band) + 1
        for channel in range(16):
            center = int(x0 + (channel + .5) * (x1 - x0) / 16)
            diff = np.max(np.abs(a[top:bottom + 1, center - 1:center + 2] - color), axis=2)
            selected = np.flatnonzero(np.any(diff <= tolerance, axis=1))
            result.append(bottom + 1 - top - selected[0] if len(selected) else 0)
    assert len(result) == 96
    return np.asarray(result)


def picture(raw):
    return np.asarray(Image.open(io.BytesIO(raw)).convert('RGB'))


def author_calls(path):
    sheet = load_workbook(path, read_only=True, data_only=True)['Supplementary Table 3']
    it = iter(sheet.values)
    fields = list(next(it))
    col = {key: fields.index(key) for key in ['VARIANT_CLASS', 'SAMPLE', 'TYPE', 'VAF']}
    by_sample = {key: Counter() for key in SAMPLES.values()}
    n = 0
    all_ids = set()
    all_by_sample = Counter()
    for row in it:
        n += 1
        sid = row[col['SAMPLE']]
        all_ids.add(sid)
        if sid not in by_sample or row[col['TYPE']] != 'SNV':
            continue
        all_by_sample[sid] += 1
        if float(row[col['VAF']]) < .005:
            channel = row[col['VARIANT_CLASS']]
            if channel not in CHANNELS:
                raise ValueError('Non-SBS96 label in selected SNVs')
            by_sample[sid][channel] += 1
    assert n == 175469
    return n, len(all_ids), all_by_sample, {sid: np.array([counter[c] for c in CHANNELS])
                                           for sid, counter in by_sample.items()}


def analyze(sources):
    try:
        import pymupdf
    except ImportError:
        import fitz as pymupdf
    nb = json.loads((sources / 'P036-notebook.ipynb').read_text())
    cells = nb['cells']
    burden_code = ''.join(cells[11]['source'])
    assert all(text in burden_code for text in ["['total']>3500000000", "pearsonr(blood_corr2['TWIN'], blood_corr2['muts'])"])
    note = sources / 'P036-MOESM1.pdf'
    with pymupdf.open(str(note)) as doc:
        prose = ' '.join(' '.join(page.get_text().split()) for page in doc)
        assert '27 samples to NanoSeq' in prose and re.search(r'0\.87, P = 2\.7e-06', prose)
        info, = doc[2].get_image_info(xrefs=True)
        pdf = picture(doc.extract_image(info['xref'])['image'])
    assert pdf.shape == (867, 1197, 3)
    png = []
    for n in (18, 19, 20, 21):
        value, = [o['data']['image/png'] for o in cells[n]['outputs'] if 'image/png' in o.get('data', {})]
        png.append(picture(base64.b64decode(''.join(value))))
    scopes = [(653, 659, 722, 83, 450), (515, 521, 584, 83, 450),
              (653, 659, 722, 490, 858), (515, 521, 584, 493, 858)]
    rows, sample_count, counts, profiles = author_calls(sources / 'P036-MOESM3.xlsx')
    comparisons = {}
    sensitivities = {}
    for tolerance in [0, 5, 10, 20, 40]:
        notebook = [pixels(v, 30, 40, 171, 0, v.shape[1], NOTEBOOK_COLORS, tolerance) for v in png]
        printed = [pixels(pdf, *scope, PAPER_COLORS, tolerance) for scope in scopes]
        for j, (tissue, sid) in enumerate(SAMPLES.items()):
            i = 2 * j
            targeted, nano = notebook[i:i + 2]
            fitted, published = printed[i:i + 2]
            sensitivities.setdefault(tissue, []).append(dict(color_tolerance=tolerance,
                pdf_cross_assay=cosine(fitted, published), notebook_cross_assay=cosine(targeted, nano)))
            if tolerance == 5:
                comparisons[tissue] = dict(channels=96, targeted_SNVs=counts[sid],
                    targeted_SNVs_VAF_below_0_005=int(profiles[sid].sum()),
                    targeted_table_vs_notebook=cosine(profiles[sid], targeted),
                    targeted_table_vs_published_plot=cosine(profiles[sid], fitted),
                    targeted_table_vs_NanoSeq_notebook=cosine(profiles[sid], nano),
                    targeted_table_vs_NanoSeq_published_plot=cosine(profiles[sid], published),
                    targeted_notebook_vs_published_plot=cosine(targeted, fitted),
                    NanoSeq_notebook_vs_published_plot=cosine(nano, published),
                    cross_assay_from_notebook=cosine(targeted, nano), cross_assay_from_published_plot=cosine(fitted, published),
                    paper_caption=.96 if tissue == 'kidney' else .97)
    stdout = ''.join(cells[24]['outputs'][0]['text'])
    rows_in_notebook = [list(map(float, line.split())) for line in stdout.strip().splitlines()]
    assert len(rows_in_notebook) == 3 and all(len(row) == 2 for row in rows_in_notebook)
    summary = {name: dict(notebook_median=pair[0], notebook_mean=pair[1], published_mean=mean)
               for name, pair, mean in zip(['same_sample', 'same_tissue', 'random'], rows_in_notebook, [.94, .87, .46])}
    return dict(software_version='3.5.5', study_samples=27, headline_targeted_samples=168, headline_patients=22,
                historical_refit=False, targeted_variant_table_rows=rows,
                targeted_variant_table_distinct_source_ids=sample_count,
                burden=dict(prose_r=.87, prose_p=2.7e-6, printed_panel_C_r=.88, printed_panel_C_p=1.4e-6,
                            figure_rgb_sha256=sha256(pdf.tobytes()).hexdigest(),
                            printed_label_source='Supplementary Note p. 3, panel c, visible inset; transcription',
                            author_selection='Use corrected row, highest muts among alternative comparisons per sample, then total > 3500000000.',
                            axes='Targeted mutations per cell per Mb versus corrected NanoSeq mutation count (muts); error bars are burden confidence bounds multiplied by total.',
                            exact_point_table_available=False),
                spectra=dict(comparisons=comparisons, color_threshold_sensitivity=sensitivities,
                             notebook_summary=summary, raw_NanoSeq_96_channels_available=False,
                             scope='Linear plotted bar heights, with six source-color bands and 16 channels per band; independently verified against full targeted-table classifications. Heights have finite pixel precision.'),
                efficiency='The author notebook selects EFFICIENCY and DUPLICATE_RATE and displays records at efficiency >= 0.04. Underlying duplex efficiency and read-bundle records were not deposited.',
                historical_inputs='Restricted EGA reads; unarchived original variants, opportunities, burden and duplex efficiency inputs.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = analyze(args.sources)
    with args.out.open('x') as fp:
        json.dump(result, fp, indent=2)
        fp.write('\n')
