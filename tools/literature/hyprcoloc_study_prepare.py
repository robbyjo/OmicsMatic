"""Align the R034 biomarker effects to the identical FinnGen ALT allele."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path


def collect(path, kind, spec):
    groups = defaultdict(list)
    stats = Counter()
    with gzip.open(path, 'rt', encoding='utf-8') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            stats['input'] += 1
            if kind == 'icp':
                a, b = row['alt'], row['ref']
                chrom, pos = row['#chrom'], int(row['pos'])
                ef, se, rs = row['beta'], row['sebeta'], row['rsids']
            else:
                chrom, pos = row['chromosome'], int(row['base_pair_location'])
                source = row['variant_id'].split('_')
                lo, hi = spec['hg19_bounds']
                if len(source) < 4 or source[0] != chrom or not lo <= int(source[1]) <= hi:
                    stats['outside_original_interval'] += 1
                    continue
                a, b = row['effect_allele'], row['other_allele']
                ef, se, rs = row['beta'], row['standard_error'], row['rsid']
            if a == b or not all(re.fullmatch('[ACGT]+', x) for x in (a, b)):
                stats['unsupported_alleles'] += 1
                continue
            try:
                effect, stderr = float(ef), float(se)
            except ValueError:
                effect, stderr = math.nan, math.nan
            if not math.isfinite(effect) or not math.isfinite(stderr) or stderr <= 0:
                stats['invalid_numeric'] += 1
                continue
            groups[(chrom, pos, tuple(sorted((a, b))))].append((a, b, ef, se, rs))
    stats['duplicate_records'] = sum(len(rows) for rows in groups.values() if len(rows) > 1)
    return {key: rows[0] for key, rows in groups.items() if len(rows) == 1}, stats


def prepare(inputs, out):
    out.mkdir()
    results = {}
    for gene, spec in json.loads((inputs / 'ranges.json').read_text()).items():
        path = out / gene
        path.mkdir()
        nmr, ns = collect(inputs / (gene + '-nmr.tsv.gz'), 'nmr', spec)
        icp, ds = collect(inputs / (gene + '-icp.tsv.gz'), 'icp', spec)
        keys = sorted(icp.keys() & nmr.keys())
        flips = 0
        with ExitStack() as stack:
            def writer(name, columns):
                handle = stack.enter_context((path / name).open('w', newline=''))
                w = csv.writer(handle, delimiter='\t', lineterminator='\n')
                w.writerow(columns)
                return w
            betas = writer('betas.tsv', ['variant', spec['trait'], 'ICP'])
            ses = writer('ses.tsv', ['variant', spec['trait'], 'ICP'])
            markers = writer('markers.tsv', ['variant', 'finngen_rsids', 'nmr_rsid', 'nmr_beta_flipped'])
            for key in keys:
                alt, ref, fb, fs, frs = icp[key]
                effect_allele, _, nb, nse, nrs = nmr[key]
                flip = alt != effect_allele
                flips += flip
                name = ':'.join([key[0], str(key[1]), ref, alt])
                betas.writerow([name, str(-float(nb)) if flip else nb, fb])
                ses.writerow([name, nse, fs])
                markers.writerow([name, frs, nrs, int(flip)])
        results[gene] = dict(trait=spec['trait'], nmr=ns, icp=ds, matched=len(keys),
            nmr_only=len(nmr)-len(keys), finngen_only=len(icp)-len(keys), flipped=flips,
            sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(path.iterdir())})
    (out / 'harmonization.json').write_text(json.dumps(results, indent=2) + '\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs', type=Path)
    p.add_argument('out', type=Path)
    args = p.parse_args()
    prepare(args.inputs, args.out)
