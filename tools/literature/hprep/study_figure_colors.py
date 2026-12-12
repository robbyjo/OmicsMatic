"""Read display-level threshold classes from the pinned P046 Extended Data Fig. 1f.

Requires PyMuPDF, Pillow and NumPy. All pixel indices use the original embedded
JPEG, with its top-left pixel at (0,0). No page screenshot or resampling is used.
"""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pymupdf
from PIL import Image


PAPER_SHA = '82ff7df9c9e33b35ba3b067802fa7c64ff53483d20bdd1290bde57b78f11bdc7'
JPEG_SHA = '277cb377089d0a68bfdc77735b84a767258056284b40997acb4cd9281b337d56'
ROW_LABELS = 'MG_R1 MG_R2 MG_R3 OPC_R1 OPC_R2 OPC_R3 vRG_R1 oRG_R1 vRG_R2 oRG_R2 oRG_R3 vRG_R3'.split()
TICKS = [1, 0.95, 0.9, 0.85, 0.8, 0.75]
PRIMARY_TOLERANCE = 25


def sha(data):
    return hashlib.sha256(data).hexdigest()


def spans(mask, offset=0):
    active = np.flatnonzero(mask)
    groups = np.split(active, np.flatnonzero(np.diff(active) > 1) + 1)
    return [(int(group[0]) + offset, int(group[-1]) + offset) for group in groups if group.size]


def extract(pdf):
    if sha(pdf.read_bytes()) != PAPER_SHA:
        raise ValueError('Expected the versioned original article PDF listed in P046-FIGURE.json')
    with pymupdf.open(pdf) as document:
        images = document[15].get_images(full=True)
        if len(images) != 1:
            raise ValueError('Expected the one embedded source image on page 16')
        image = document.extract_image(images[0][0])
    if image['ext'] != 'jpeg' or sha(image['image']) != JPEG_SHA:
        raise ValueError('Unexpected embedded figure encoding or bytes')
    with Image.open(io.BytesIO(image['image'])) as decoded:
        if decoded.mode != 'RGB' or decoded.size != (4245, 3948):
            raise ValueError('Expected the original 4245 by 3948 RGB figure')
        return np.asarray(decoded, dtype=np.int16)


def cells(image):
    # These cuts pass through the complete visually identified panel f grid.
    vertical = spans(image[1670, 2950:3820].max(axis=1) < 80, 2950)
    horizontal = spans(image[1620:2620, 3000].max(axis=1) < 80, 1620)
    if len(vertical) != 13 or len(horizontal) != 13:
        raise ValueError('Expected thirteen horizontal and vertical rule lines')
    def centers(lines):
        return [(left[1] + right[0]) // 2 for left, right in zip(lines, lines[1:])]
    matrix = []
    deviation = 0
    for y in centers(horizontal):
        row = []
        for x in centers(vertical):
            patch = image[y-15:y+16, x-15:x+16]
            deviation = max(deviation, int(np.ptp(patch, axis=(0, 1)).max()))
            row.append(np.median(patch, axis=(0, 1)).astype(int))
        matrix.append(row)
    return np.array(matrix), vertical, horizontal, deviation


def column_orders(matrix):
    # In an HPRep similarity matrix, self comparisons occupy the highest
    # displayed class. Copies of that color may also occur off the diagonal.
    peak = matrix[0, 0]
    options = [np.flatnonzero((row == peak).all(axis=1)).tolist() for row in matrix]
    complete = []
    def extend(used):
        row = len(used)
        if row == len(options):
            complete.append(used)
            return
        for column in options[row]:
            if column not in used and all(np.array_equal(matrix[row, used[k]], matrix[k, column]) for k in range(row)):
                extend(used + [column])
    extend([])
    return complete


def classify(distance, threshold, tolerance):
    matches = np.flatnonzero(distance <= tolerance)
    if not matches.size:
        raise ValueError('No legend color is close enough to this cell')
    if int(matches[-1]) < threshold[0]:
        return 'above'
    if int(matches[0]) > threshold[1]:
        return 'below'
    return 'indeterminate'


def audit(args):
    image = extract(args.pdf)
    figure = json.loads(args.figure_receipt.read_bytes())
    with args.libraries.open(encoding='utf-8', newline='') as source:
        crosswalk = {row['figure_label']: row['published_library'] for row in csv.DictReader(source, delimiter='\t')}
    if figure['displayed_row_labels'] != ROW_LABELS or set(crosswalk) != set(ROW_LABELS) or len(set(crosswalk.values())) != 12:
        raise ValueError('The twelve audited source labels and unique library IDs must agree')
    matrix, vertical, horizontal, deviation = cells(image)
    orders = column_orders(matrix)
    if orders != [list(range(12))]:
        raise ValueError('Could not establish a unique matching column order by symmetry and top-color diagonal')
    # The tick labels are visibly printed in descending order. Using their
    # complete glyph heights allows for font baseline and alignment uncertainty.
    ticks = spans((image[1800:2440, 4140:4245].max(axis=2) < 100).any(axis=1), 1800)
    if len(ticks) != len(TICKS):
        raise ValueError('The printed legend must contain six separately located tick labels')
    top_bottom = spans(image[1800:2450, 4118].min(axis=1) < 235, 1800)
    if len(top_bottom) != 1:
        raise ValueError('Expected one continuous colored bar')
    top, bottom = top_bottom[0]
    bar = image[top:bottom+1, 4112:4128]
    palette = np.median(bar, axis=1).astype(int)
    threshold = np.array(ticks[TICKS.index(0.9)]) - top
    row0_distance = abs(palette[:20] - matrix[0, 0]).max(axis=1).min()
    if row0_distance != 0:
        raise ValueError('Top displayed color and diagonal do not agree')
    tolerances = [8, 10, 12, 15, 20, PRIMARY_TOLERANCE]
    counts = {t: {'within': Counter(), 'between': Counter()} for t in tolerances}
    pair_text = io.StringIO()
    pairs = csv.writer(pair_text, delimiter='\t', lineterminator='\n')
    pairs.writerow(['first_label', 'second_label', 'first_library', 'second_library', 'group', 'threshold_class'])
    saturated = []
    distances = []
    for i, a in enumerate(ROW_LABELS):
        for j in range(i+1, 12):
            b = ROW_LABELS[j]
            group = 'within' if a.split('_')[0] == b.split('_')[0] else 'between'
            dist = abs(palette - matrix[i, j]).max(axis=1)
            distances.append(int(dist.min()))
            if np.array_equal(matrix[i, j], matrix[0, 0]):
                saturated.append([a, b])
            for t in tolerances:
                counts[t][group][classify(dist, threshold, t)] += 1
            pairs.writerow([a, b, crosswalk[a], crosswalk[b], group, classify(dist, threshold, PRIMARY_TOLERANCE)])
    def aggregate(counter):
        return {g: {key: c[key] for key in ('above', 'below', 'indeterminate')} for g, c in counter.items()}
    encoded_pairs = pair_text.getvalue().encode()
    result = dict(paper_id='P046', figure='Extended Data Fig. 1f', pdf_page=16, article_pdf_sha256=PAPER_SHA,
        source_url='https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/PMC13668669.1.pdf',
        underlying_numeric_matrix_available=False, embedded_image='RGB JPEG, 4245 by 3948 pixels', embedded_jpeg_sha256=JPEG_SHA,
        extraction='Decode the embedded JPEG at its native dimensions. Evaluate the median RGB of each central 31 by 31 pixel patch.',
        vertical_grid_rule_pixel_spans=vertical, horizontal_grid_rule_pixel_spans=horizontal,
        grid_patch_max_channel_range=deviation, distinct_cell_colors=len(np.unique(matrix.reshape(-1, 3), axis=0)),
        printed_rows=ROW_LABELS, inferred_left_to_right_columns=ROW_LABELS,
        symmetric_top_color_diagonal_assignments=len(orders), saturated_off_diagonal_pairs=saturated,
        ordered_tick_labels=TICKS, tick_glyph_y_spans=ticks, legend_y_extent=top_bottom[0],
        threshold=0.9, conservative_threshold_glyph_y_span=ticks[2], legend_x_pixels_inclusive=[4112, 4127],
        max_within_row_legend_channel_range=int(np.ptp(bar, axis=1).max()),
        max_cell_to_nearest_legend_channel_difference=max(distances), primary_channel_tolerance=PRIMARY_TOLERANCE,
        interpretation='Above or below requires every compatible legend row to fall strictly above or below the full printed 0.9 glyph. All other pairs are indeterminate. Unequal plateau widths, JPEG encoding and unreported plotting breaks prevent a continuous coefficient assignment.',
        unique_off_diagonal_pairs=len(distances), within_type_pairs=12, between_type_pairs=54,
        primary=aggregate(counts[PRIMARY_TOLERANCE]), sensitivity={str(t): aggregate(counts[t]) for t in tolerances},
        class_tsv_sha256=sha(encoded_pairs), figure_audit_sha256=sha(args.figure_receipt.read_bytes()),
        library_crosswalk_sha256=sha(args.libraries.read_bytes()), script_sha256=sha(Path(__file__).read_bytes()))
    if args.pairs_out:
        with args.pairs_out.open('xb') as output:
            output.write(encoded_pairs)
    return result


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--pdf', type=Path, required=True)
    cli.add_argument('--figure-receipt', type=Path, required=True)
    cli.add_argument('--libraries', type=Path, required=True)
    cli.add_argument('--pairs-out', type=Path)
    args = cli.parse_args()
    print(json.dumps(audit(args), indent=2))
