"""Compare the R007 mixed-model estimates and plotted intervals to its archived author notebook and vector figure."""
import argparse
import collections
import csv
import hashlib
import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
HELPERS = HERE.parent / 'lme4'
sys.path.insert(0, str(HELPERS))
from r007_rebuild import notebook

ORDER = ['cell_typeLuminal', 'age', 'genotypeBRCA2', 'genotypeWT']
FORMULA = 'percentage_aneuploidy ~ age + cell_type + genotype + (1|sample)'


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def table_from_notebook(source, destination):
    observations, printed = notebook(source)
    selected = [r for r in observations if r['cell_type'] != 'All cells']
    donors = collections.Counter(r['sample'] for r in selected)
    check((len(observations), len(selected), len(donors), list(donors.values()).count(2)) == (66, 38, 28, 10),
          'Changed author model table or donor composition')
    totals = [sum(int(r[k]) for r in selected) for k in ('n_aneuploid', 'n_cells')]
    check(totals == [1552, 47236], 'Changed model cell group counts')
    with destination.open('x', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['percentage_aneuploidy','age','cell_type','genotype','sample'])
        for r in selected:
            response = 100 * int(r['n_aneuploid']) / int(r['n_cells'])
            check(abs(response - r['f_aneuploid']) < 1e-12, 'Published cell group percentage changed')
            writer.writerow([response,float(r['age']),r['cell_type'],r['genotype'],r['sample']])
    return printed


def compare_rows(expected, observed, key, tolerances):
    left = {r[key]: r for r in expected}
    right = {r[key]: r for r in observed}
    check(len(left) == len(expected) == len(right) == len(observed) and left.keys() == right.keys(), 'Different coefficient sets')
    maxima = {}
    for field, tolerance in tolerances.items():
        delta = max(abs(float(left[k][field]) - float(right[k][field])) for k in left)
        check(math.isfinite(delta) and delta <= tolerance, f'{field} differs by {delta}, tolerance {tolerance}')
        maxima[field] = delta
    return maxima


def native_plot(svg, table, figure):
    doc = ET.parse(svg)
    ns = {'s': 'http://www.w3.org/2000/svg'}
    groups = doc.findall('.//s:g[@data-term]', ns)
    check([g.get('data-term') for g in groups] == ORDER == [r['term'] for r in table], 'Incorrect plotted order')
    ticks = {}
    for text in doc.findall('.//s:text', ns):
        if text.get('text-anchor') == 'middle' and text.text is not None:
            try:
                ticks[float(text.text)] = float(text.attrib['x'])
            except ValueError:
                continue
    check(sorted(ticks) == [-4,-2,0,2,4], 'Different R007 axis ticks')
    scale = (ticks[4] - ticks[-4]) / 8
    errors = []
    for g, row in zip(groups, table):
        term = row['term']
        line, = g.findall('s:line',ns)
        point, = g.findall('s:circle',ns)
        est = (float(point.attrib['cx']) - ticks[0]) / scale
        check(abs(est - float(row['estimate'])) < 1e-10, 'SVG point does not represent the fitted coefficient')
        for name, edge, original in zip(('x1','x2'),('lower','upper'),figure[term]['interval_read_from_plot']):
            value = (float(line.attrib[name]) - ticks[0]) / scale
            check(abs(value - float(row[edge])) < 1e-10, 'SVG and interval TSV disagree')
            errors.append(abs(value - original))
        check(g.findall('s:text',ns)[-1].text == row['label'] == figure[term]['printed_label'], 'Effect label disagrees with author figure')
    check(max(errors) < 0.00032, 'Native forest differs from author vector endpoint beyond figure precision')
    return max(errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--author-zip', type=Path, required=True, help='Unchanged Zenodo release 13904326')
    parser.add_argument('--out', type=Path, required=True, help='New private comparison directory')
    parser.add_argument('--rscript', default='Rscript')
    parser.add_argument('--jar', type=Path, help='Run native package checks after the direct R and PDF checks')
    args = parser.parse_args()
    check(sha(args.author_zip) == '50887d38b69b4ffd10b8e117d9557930df41d1ea247a0c102b3fbb062cd526bf','Incorrect author archive')
    out = args.out.resolve()
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    source = out/'study.tsv'
    printed = table_from_notebook(args.author_zip, source)
    subprocess.run([args.rscript,'--vanilla',str(HERE/'check_r007.R'),str(source),str(out)],check=True)
    fixed = rows(out/'fixed-effects.tsv')
    limits = {'estimate':5.01e-6,'std_error':5.01e-6,'df':5.01e-6,'statistic':5.01e-4,'p_value':5.01e-7}
    printed_error = compare_rows([dict(term=k,**v) for k,v in printed.items()], fixed,'term',limits)
    subprocess.run([sys.executable,str(HELPERS/'r007_figure.py'),str(args.author_zip),str(out),str(out/'figure.json')],check=True)
    figure = json.loads((out/'figure.json').read_text())
    result = dict(paper='R007',observations=38,donors=28,source_sha256=sha(args.author_zip),
                  versions=rows(out/'versions.tsv')[0],model_sha256=sha(source),maximum_difference_from_printed_summary=printed_error,
                  four_published_effects=figure)
    if args.jar:
        cmd = ['java','-jar',str(args.jar.resolve()),'lme4']
        common = ['--input',str(source),'--formula',FORMULA,'--family','gaussian','--no-config','--no-log']
        forest, satt = out/'plot-model', out/'fit-satterthwaite'
        subprocess.run(cmd+['plot-model',*common,'--terms',','.join(ORDER),'--out',str(forest)],check=True)
        subprocess.run(cmd+['fit',*common,'--interval-method','satterthwaite','--out',str(satt)],check=True)
        tol = {'lower':5e-7,'upper':5e-7,'df':1e-4}
        result.update(jar_sha256=sha(args.jar), native_fixed_effects=compare_rows(fixed, rows(forest/'fixed-effects.tsv'),'term',
                        {'estimate':1e-7,'std_error':1e-7,'statistic':1e-6}),
                      native_inference=compare_rows(fixed,rows(forest/'inference.tsv'),'term',{'df':1e-4,'p_value':1e-7}),
                      residual_intervals=compare_rows(rows(out/'ci.tsv'),rows(forest/'confidence-intervals.tsv'),'term',tol),
                      satterthwaite_intervals=compare_rows(rows(out/'satterthwaite-ci.tsv'),rows(satt/'confidence-intervals.tsv'),'term',tol),
                      maximum_native_endpoint_error_vs_author_vector=native_plot(forest/'forest.svg',rows(forest/'forest.tsv'),figure))
    (out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
