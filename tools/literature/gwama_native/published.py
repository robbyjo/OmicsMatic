# SPDX-License-Identifier: GPL-3.0-or-later
"""Check published selection and test statistics without inferring unavailable study SEs."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

FILES = {
    'P074': ('PMC12807872', '41588_2025_2417_MOESM4_ESM.xlsx',
             'af83d684706414faa7d86f00a6be42d4d742693a239caa7454845c8de2477e46'),
    'R047': ('PMC12443626', '41586_2025_9272_MOESM4_ESM.xlsx',
             '4f4378c1839bcde87b58fa3d1ebd95f60bdcfa36d8cb8de14fc58a33ae4892ad')
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def java(args, records):
    command = [args.java, '-cp', str(args.jar.resolve(strict=True)),
               str(Path(__file__).resolve().with_name('PublishedGwama.java'))]
    lines = ''.join('\t'.join(map(str, row)) + '\n' for row in records)
    output = subprocess.run(command, input=lines, stdout=subprocess.PIPE, check=True,
                            text=True, encoding='utf8', timeout=180).stdout.splitlines()
    require(len(output) == len(records), 'Unexpected number of Java results')
    return output


def leads(args, book):
    table = list(book['ST3'].values)
    require(table[2][5:9:3] == ('RAF','Q P-value') and table[2][27]=='effects', 'ST3 column changes')
    require(any('?: missing' in str(r[0]) for r in table), 'Check direction code legend')
    rows = [r for r in table[3:] if r[2]]
    require(len(rows) == len({r[1] for r in rows}) == 261, 'Expected 261 unique loci')
    options = []
    for row in rows:
        risk, q, effects = row[5], row[8], row[27]
        require(set(effects) <= set('+-?') and 0 <= risk <= 1 and 0 <= q <= 1, 'ST3 value changes')
        options.append(('selection', min(risk,1-risk), len(effects)-effects.count('?'), q))
    decisions = java(args, options)
    st4 = list(book['ST4'].values)
    require(st4[2][0:9:4] == ('rsID','Risk allele','Q-value'), 'ST4 column changes')
    expected = [r for r in st4[3:] if r[2]]
    selected = {(r[0],r[1].replace('_',':'),r[5],r[8]): r[4] for r,v in zip(rows, decisions)
                if v == 'true\ttrue'}
    published = {(r[0],r[1],r[5],r[8]): r[4] for r in expected}
    require(len(selected) == len(expected) == len(published) and selected.keys() == published.keys(),
            'Lead set, location, RAF or published Q P-value differs between ST3 and ST4')
    conflicts = [dict(rsid=k[0], ST3=selected[k], ST4=published[k]) for k in sorted(selected)
                 if selected[k] != published[k]]
    if conflicts:
        print('WARNING. ST3 and ST4 disagree on risk alleles. Resolve against the original '
              'cohort summaries before orienting or pooling these effects.', conflicts, file=sys.stderr)
    return dict(leads=len(rows), included=sum(v.startswith('true\t') for v in decisions),
                included_in_sensitivity=len(selected), matching_ST4_id_position_raf_q=True,
                risk_allele_discrepancies=conflicts,
                by_analysis=dict(collections.Counter(r[2] for r in rows)),
                plus_minus=sum(x[2] for x in options), question_marks=sum(r[27].count('?') for r in rows),
                sensitivity_ids=sorted(x[0] for x in selected), threshold=0.05/261,
                scope='Screen at printed RAF and Q P-value with study count from ST3 directions. '
                      'This does not refit the published associations.')


def bounds(effect, se, odds):
    # Conservative range over independent half-unit perturbations in the last
    # reported decimal. The OR transformation shares the effect in two terms.
    d = 0.5e-6
    lo, hi = effect-d, effect+d
    if not (se > d and math.isfinite(effect) and math.isfinite(se)):
        return
    if odds:
        if lo <= 1.96*(se+d):
            return
        beta = math.log(effect)
        log_se = -math.log1p(-1.96*se/effect)/1.96
        min_se = -math.log1p(-1.96*(se-d)/hi)/1.96
        max_se = -math.log1p(-1.96*(se+d)/lo)/1.96
        lo, hi = math.log(lo), math.log(hi)
    else:
        beta, log_se, min_se, max_se = effect, se, se-d, se+d
    minimum = 0 if lo <= 0 <= hi else min(abs(lo), abs(hi))
    return (beta, log_se), (minimum, max_se), (max(abs(lo), abs(hi)), min_se)


def tails(args, sheet, odds, writer):
    it = sheet.iter_rows(min_row=2, values_only=True)
    header = next(it)
    i = header.index('LOG10P_RandomEffect')
    expected = ('OR_RandomEffect', 'OR_SE_RandomEffect') if odds else ('BETA_RandomEffect', 'SE_RandomEffect')
    require(header[i+1:i+3] == expected, 'Study output schema changed')
    queries, labels = [], []
    counts = collections.Counter()
    for index, row in enumerate(it, 3):
        p, effect, se = row[i:i+3]
        counts['rows'] += 1
        values = bounds(effect, se, odds)
        if not values:
            writer.writerow((sheet.title,index,'unsupported',p,'NA','NA','NA'))
            counts['unsupported'] += 1
            continue
        labels.append((index,p))
        queries.extend(('tail', b, s) for b,s in values)
    scores = list(map(float, java(args, queries)))
    differences = []
    for j,(index,p) in enumerate(labels):
        observed, low, high = scores[3*j:3*j+3]
        require(low <= observed <= high, 'Invalid tail bounds')
        if p == '>300':
            counts['censored'] += 1
            ok = high > 300
        else:
            require(isinstance(p,(int,float)) and math.isfinite(p) and p >= 0, 'Unexpected probability encoding')
            counts['numeric'] += 1
            ok = low <= p+0.5e-6 and high >= p-0.5e-6
            if math.isfinite(observed):
                differences.append(abs(p-observed))
            else:
                counts['numeric_with_zero_tail'] += 1
        if observed == math.inf:
            counts['zero_tail'] += 1
        counts['compatible' if ok else 'outside'] += 1
        writer.writerow((sheet.title,index,'compatible' if ok else 'outside',p,observed,low,high))
    require(counts['rows'] == counts['compatible']+counts['outside']+counts['unsupported'], 'Row accounting')
    return dict(counts, median_abs_log10p_error_finite=statistics.median(differences),
                max_abs_log10p_error_finite=max(differences), finite_differences=len(differences))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--jar', type=Path, required=True)
    p.add_argument('--java', default='java')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    try:
        import openpyxl
        for _,name,digest in FILES.values():
            require(hashlib.sha256((args.source/name).read_bytes()).hexdigest()==digest,
                    f'Unexpected workbook. Restore the recorded edition of {name}')
    except (ImportError, FileNotFoundError) as e:
        print('SKIP3. Supply openpyxl and both published workbooks where permitted.',e,file=sys.stderr)
        return 3
    args.out.mkdir(parents=True, exist_ok=False)
    report = dict(study_refit=False, sources={})
    for label,(pmcid,name,digest) in FILES.items():
        report['sources'][label] = dict(sha256=digest,
            url=f'https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.1/{name}')
        book = openpyxl.load_workbook(args.source/name,read_only=True,data_only=True)
        try:
            if label == 'P074':
                report[label] = leads(args,book)
            else:
                with (args.out/'R047.tsv').open('x',encoding='utf8',newline='') as stream:
                    writer = csv.writer(stream,delimiter='\t',lineterminator='\n')
                    writer.writerow(['sheet','row','status','reported','calculated','lower','upper'])
                    report[label] = dict(quantitative=tails(args,book['a.QuantitativeTraits'],False,writer),
                        binary=tails(args,book['b.BinaryDiseaseOutcomes'],True,writer),
                        assumption='Six-decimal sensitivity envelope for printed effects, SE and negative log10 P. '
                                   'OR SE interpreted using the GWAMA lower-limit convention. '
                                   'Compatibility does not establish agreement of the underlying estimates.')
        finally:
            book.close()
    (args.out/'published.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n',encoding='utf8')
    print(json.dumps(report))
    return 0


if __name__ == '__main__':
    sys.exit(main())
