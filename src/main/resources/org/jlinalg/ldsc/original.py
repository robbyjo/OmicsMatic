# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the installed bulik/ldsc command and export its full-precision return objects."""
from __future__ import print_function

import hashlib
import json
import math
import os
import runpy
import sys


class Missing(Exception):
    pass


def stamp(path):
    s = os.stat(path)
    return (s.st_dev, s.st_ino, s.st_size, s.st_mtime)


def identify(path):
    if not os.path.isfile(path):
        raise Missing("Restore the required LDSC source or reference file: " + path)
    before = stamp(path)
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''):
            digest.update(chunk)
    if before != stamp(path):
        raise ValueError("File changed while identifying it: " + path)
    return before, digest.hexdigest()


def save_json(path, value):
    with open(path, 'w') as f:
        json.dump(value, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


def references(q, parser, notices):
    refs = {}
    for key in ('ref-ld', 'ref-ld-chr', 'w-ld', 'w-ld-chr'):
        for pre in q.get(key, '').split(',') if key in q else []:
            if key.endswith('-chr'):
                # Original 1.0.0 reads every autosome; 1.0.1 discovers the available shards.
                chromosomes = parser.get_present_chrs(pre, 23) if hasattr(parser, 'get_present_chrs') else range(1, 23)
                if not chromosomes:
                    raise Missing("Restore chromosome-sharded LD-score files for --" + key + " " + pre)
                if len(chromosomes) < 22:
                    notices.append("--" + key + " uses only autosomes " + ','.join(map(str, chromosomes)) +
                                   ". Check genome coverage before interpreting the regression.")
                prefixes = [parser.sub_chr(pre, chrom) for chrom in chromosomes]
            else:
                prefixes = [pre]
            try:
                suffix = parser.which_compression(prefixes[0] + '.l2.ldscore')[0]
            except (IOError, OSError):
                raise Missing("Restore plain, gzip or bzip2 .l2.ldscore files for --" + key + " " + pre)
            for prefix in prefixes:
                paths = [prefix + '.l2.ldscore' + suffix]
                if key.startswith('ref-') and 'm' not in q:
                    paths.append(prefix + ('.l2.M' if q.get('not-m-5-50') else '.l2.M_5_50'))
                for path in paths:
                    refs.setdefault(path, []).append(key)
    return refs


def field(x):
    if x is None or x == 'NA':
        return 'NA'
    x = float(x)
    return 'NA' if math.isinf(x) or math.isnan(x) else format(x, '.17g')


def tsv(path, columns, rows):
    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in rows:
            f.write('\t'.join(row) + '\n')


def project(q, out, model, reg, notices):
    pair = q['operation'] == 'rg-original'
    fits = [model.hsq1, model.hsq2] if pair else [model]
    rows = []
    for i, h in enumerate(fits):
        cv = None
        if 'samp-prev' in q:
            p, k = [float(q[key].split(',')[i]) for key in ('samp-prev', 'pop-prev')]
            if not math.isnan(p):
                cv = reg.h2_obs_to_liab(1, p, k)
        values = [h.tot, h.tot_se, None if cv is None else cv * h.tot,
                  None if cv is None else cv * h.tot_se, h.intercept, h.intercept_se,
                  h.mean_chisq, h.lambda_gc, getattr(h, 'ratio', None),
                  getattr(h, 'ratio_se', None), h.n_blocks]
        row = ['trait' + str(i + 1)] + [field(v) for v in values]
        if row[1] == 'NA' or row[2] == 'NA':
            notices.append("Heritability or its uncertainty is nonfinite for " + row[0] + ". Inspect the original log and reference overlap.")
        rows.append(row)
    tsv(os.path.join(out, 'heritability.tsv'),
        'trait h2_observed se_observed h2_liability se_liability intercept intercept_se mean_chisq lambda_gc ratio ratio_se blocks'.split(), rows)
    if pair:
        status = 'reportable'
        if model._negative_hsq:
            status = 'nonpositive_h2'
        elif any('rg was out of bounds' in message for message in notices):
            # The CLI can parse --return-silly-things without forwarding it to RG.summary().
            # Preserve the admission decision from the actual installed command.
            status = 'rg_out_of_bounds'
        elif field(model.rg_ratio) == 'NA' or field(model.rg_se) == 'NA':
            status = 'nonfinite'
        rg = [model.rg_ratio, model.rg_se, model.z, model.p] if status == 'reportable' else [None] * 4
        if status != 'reportable':
            notices.append('Original rg is unreportable (' + status + '). Check trait heritabilities, allele alignment, and intercept constraints.')
        cov = model.gencov
        values = rg + [cov.tot, cov.tot_se, cov.intercept, cov.intercept_se]
        tsv(os.path.join(out, 'rg.tsv'), 'trait1 trait2 status rg se z p gencov_observed gencov_se gencov_intercept gencov_intercept_se'.split(),
            [['trait1', 'trait2', status] + [field(v) for v in values]])


def main(q, out):
    script = q['ldsc']
    bindir = os.path.dirname(script)
    sys.path.insert(0, bindir)
    try:
        version = runpy.run_path(script, run_name='ldsc_identification')['__version__']
        import ldscore.sumstats as ss
        import ldscore.parse as parser
        import ldscore.regressions as reg
    except (ImportError, SyntaxError) as e:
        raise Missing("Restore the compatible upstream LDSC Python environment, including NumPy, SciPy, pandas and bitarray, and set --python: " + str(e))
    if version != q['expected-version']:
        raise Missing("Installed LDSC is " + version + ". Restore release " + q['expected-version'] + " or set --expected-version to the intended release.")
    notices = []
    files = references(q, parser, notices)
    files[script] = ['original-ldsc']
    for name, mod in list(sys.modules.items()):
        if name.startswith('ldscore.') and getattr(mod, '__file__', None):
            path = os.path.abspath(mod.__file__)
            if path.endswith(('.pyc', '.pyo')):
                path = path[:-1]
            files[path] = ['original-module']
    stamps, sources = {}, []
    for path in sorted(files):
        stats, digest = identify(path)
        stamps[path] = stats
        sources.append(dict(path=path, roles=files[path], bytes=stats[2], sha256=digest))
    save_json(os.path.join(out, 'reference-inputs.json'), sources)

    pair = q['operation'] == 'rg-original'
    args = ['--rg', q['sumstats'] + ',' + q['sumstats2']] if pair else ['--h2', q['sumstats']]
    for key in ('ref-ld', 'ref-ld-chr', 'w-ld', 'w-ld-chr', 'n-blocks', 'intercept-h2', 'intercept-gencov',
                'samp-prev', 'pop-prev', 'two-step', 'chisq-max', 'm'):
        if key in q:
            args.append('--' + ('M' if key == 'm' else key) + '=' + str(q[key]))
    for key in ('no-intercept', 'not-m-5-50', 'return-silly-things'):
        if q.get(key):
            args.append('--' + ('not-M-5-50' if key == 'not-m-5-50' else key))
    args += ['--out', os.path.join(out, 'ldsc')]
    entry = 'estimate_rg' if pair else 'estimate_h2'
    stock = getattr(ss, entry)
    fits = []

    def observe(*args, **kwargs):
        model = stock(*args, **kwargs)
        fits.append(model)
        return model

    setattr(ss, entry, observe)
    original_argv = sys.argv
    try:
        sys.argv = [script] + args
        runpy.run_path(script, run_name='__main__')
    finally:
        sys.argv = original_argv
        setattr(ss, entry, stock)
    with open(os.path.join(out, 'ldsc.log')) as f:
        lines = f.read().splitlines()
    errors = [s for s in lines if s.startswith(('ERROR computing rg', 'ValueError:', 'KeyError:', 'FloatingPointError:'))]
    if errors or len(fits) != 1 or (pair and (len(fits[0]) != 1 or fits[0][0] is None)):
        raise ValueError("Check the munged SNP, allele, Z and per-SNP N fields and their reference overlap. " + ' '.join(errors[-2:]))
    notices.extend(s.strip() for s in lines if s.lstrip().startswith(('WARNING', 'Ratio < 0')))
    project(q, out, fits[0][0] if pair else fits[0], reg, notices)
    for path, initial in stamps.items():
        if stamp(path) != initial:
            raise ValueError("LDSC source or LD reference changed during regression: " + path)
    info = dict(q, version=version, warnings=notices, stock_arguments=args, python_version=sys.version)
    save_json(os.path.join(out, 'runtime.json'), info)


if __name__ == '__main__':
    try:
        with open(sys.argv[1]) as handle:
            request = json.load(handle)
        main(request, sys.argv[2])
    except Missing as e:
        sys.stdout.flush()
        print(str(e), file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        sys.stdout.flush()
        print("Check LDSC input formats, regression settings and reference overlap. " + type(e).__name__ + ": " + str(e), file=sys.stderr)
        sys.exit(2)
