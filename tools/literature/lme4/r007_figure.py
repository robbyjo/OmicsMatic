"""Read the four estimate labels and eight interval endpoints from the archived vector EDF1.pdf."""
import argparse
import csv
import io
import json
import zipfile
from pathlib import Path
from pypdf import PdfReader
from pypdf.generic import ContentStream


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_archive', type=Path)
    parser.add_argument('direct_results', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with zipfile.ZipFile(args.author_archive) as archive:
        name, = [n for n in archive.namelist() if n.endswith('/EDF1.pdf')]
        document = PdfReader(io.BytesIO(archive.read(name)))
    ops = ContentStream(document.pages[0].get_contents(), document).operations
    end, = [i for i, (a, o) in enumerate(ops) if o == b'Tj' and str(a[0]) == 'Estimates']
    start = max(i for i in range(end) if ops[i][1] == b'w' and float(ops[i][0][0]) == 1.49)
    region = ops[start:end]
    segments = [(list(map(float, a)), list(map(float, b))) for (a, oa), (b, ob)
                in zip(region, region[1:]) if oa == b'm' and ob == b'l']
    intervals = sorted([(a[1], min(a[0], b[0]), max(a[0], b[0])) for a, b in segments
                        if a[1] == b[1] and a[0] > b[0]], reverse=True)
    ticks = sorted({a[0] for a, b in segments if a[0] == b[0] and 1.7 < b[1] - a[1] < 1.8})
    labels = [str(a[0]).strip() for a, o in region if o == b'Tj']
    assert len(intervals) == 4 and len(ticks) == 5 and labels[-5:] == ['-4', '-2', '0', '2', '4']
    mm = (ticks[-1] - ticks[0]) / 8
    coefficient = {r['term']: r for r in csv.DictReader((args.direct_results/'fixed-effects.tsv').open(), delimiter='\t')}
    with (args.direct_results / 'ci.tsv').open() as f:
        reference_ci = {r['term']: r for r in csv.DictReader(f, delimiter='\t')}
    result = {}
    checked_terms = ('cell_typeLuminal', 'age', 'genotypeBRCA2', 'genotypeWT')
    for term, (_, left, right) in zip(checked_terms, intervals):
        estimate = float(coefficient[term]['estimate'])
        label = format(estimate, '.2f') + (' ***' if term == 'cell_typeLuminal' else '')
        assert label in labels
        limits = [(x - ticks[2]) / mm for x in (left, right)]
        ref = reference_ci[term]
        error = max(abs(x - float(ref[k])) for x, k in zip(limits, ('lower', 'upper')))
        assert error < 0.001
        result[term] = {'printed_label': label, 'interval_read_from_plot': limits,
                        'maximum_difference_from_residual_df_interval': error}
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
