# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native multivariate LDSC with unmodified GenomicSEM R sources.

Uses the repository's synthetic four-trait example. No package installation or
network access. Provide R/ldsc.R and R/utils.R together in --source.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[3]
PROFILE = ROOT / 'tools/literature/genomicsem/PROFILE.json'
EXAMPLE = ROOT / 'tools/literature/genomicsem_prep/make_example.py'
R_CODE = r"""
args <- commandArgs(TRUE)
if (length(args) > 1) .libPaths(c(args[-1], .Library), include.site=FALSE)
suppressPackageStartupMessages(library(readr))
suppressPackageStartupMessages(library(stringr))
options(readr.show_col_types=FALSE, readr.num_threads=1, digits=17)
source(file.path(args[1], "utils.R"))
source(file.path(args[1], "ldsc.R"))
for (dir in readLines("cases.txt")) {
  conf <- readLines(file.path(dir,"settings.txt"))
  pick <- switch(conf[1], ALL=FALSE, ODD="ODD", EVEN="EVEN", as.numeric(strsplit(conf[1],",")[[1]]))
  traits <- read.delim(file.path(dir, "reference.tsv"), stringsAsFactors=FALSE)
  obj <- ldsc(traits=file.path(dir, traits$file), trait.names=traits$trait,
              sample.prev=traits$sample_prevalence, population.prev=traits$population_prevalence,
              ld="example/ld", wld="example/wld", sep_weights=as.logical(conf[2]),
              chr=4, n.blocks=as.integer(conf[3]), stand=as.logical(conf[4]),
              select=pick, chisq.max=if (conf[5] == "NA") NA_real_ else as.numeric(conf[5]), ldsc.log=file.path(dir,"original"))
  for (key in names(obj)) {
    write.table(obj[[key]], file.path(dir, paste0(key, ".txt")), sep="\t",
                col.names=FALSE, row.names=FALSE, quote=FALSE)
  }
}
print(sessionInfo())
"""


def require(check, message):
    if not check:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, rows):
    with path.open('x', newline='', encoding='utf8') as f:
        csv.writer(f, delimiter='\t', lineterminator='\n').writerows(rows)


def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


# Prevalence positions from P131, damian-wo/MDD-pleio, commit a288c76f,
# LDSC/LDSC.all.traits.R. Apply to artificial traits, without guessing file identities.
P131 = [.075, .015, .035, .015, .015, None, .24, .07, None, .15,
        .125, .125, .075, .1, .08, .008130, .001]


def setup(root, name, select, separate, blocks, stand, threshold):
    path = root / name
    path.mkdir()
    settings = [select, str(separate).upper(), str(blocks), str(stand).upper(), str(threshold)]
    (path / 'settings.txt').write_text('\n'.join(settings) + '\n')
    header = ['trait', 'file', 'sample_prevalence', 'population_prevalence']
    columns = ['SNP', 'A1', 'A2', 'N', 'Z', 'extra']
    manifest, original = [header], [header]
    tables = []
    rng = random.Random(131)
    count = {'many': 19, 'prevalence': len(P131)}.get(name, 4)
    for j in range(1, count + 1):
        trait = f'T{j}'
        filename = trait + '.tsv'
        prevalence = ['NA', 'NA']
        if name in ('unequal', 'common') and j in (1, 3):
            prevalence = [.34, .09] if j == 1 else [.47, .14]
        if name == 'prevalence' and P131[j-1] is not None:
            prevalence = [.5, P131[j-1]]
        manifest.append([trait, filename, *prevalence])
        data = read(root / 'example' / 'inputs' / f'T{(j-1)%4+1}.tsv')
        rows = []
        if name == 'many':
            data = data[:1061]
        for i, row in enumerate(data):
            z = float(row['BETA']) / float(row['SE'])
            extra = 'ok'
            if name in ('unequal', 'common'):
                if i % 71 == j:
                    continue
                if i % 677 == j:
                    extra = 'NA'
                if i % 1013 == j:
                    z = 15
            if name == 'many':
                z = z * (1 + j / 1000)
            if name == 'prevalence':
                # Add independent noise to each synthetic trait.
                z = .8 * z + .6 * rng.gauss(0, 1)
            rows.append([row['SNP'], row['A1'], row['A2'], row['N'], z, extra])
        # Disorder the input so chromosome and position order are tested.
        if j == 3:
            rows.reverse()
        tables.append(rows)
        write(path / filename, [columns, *rows])
    if name == 'common':
        # Independent preparation for the upstream pairwise method.
        shared = set.intersection(*[{r[0] for r in rows if r[-1] != 'NA' and r[4]**2 <= threshold}
                                     for rows in tables])
        for desc, rows in zip(manifest[1:], tables):
            f = 'reference-' + desc[1]
            write(path / f, [columns, *[r for r in rows if r[0] in shared]])
            original.append([desc[0], f, *desc[2:]])
    else:
        original = manifest
    write(path / 'traits.tsv', manifest)
    write(path / 'reference.tsv', original)


def check_values(label, actual, expected):
    require(len(actual) == len(expected) and len(actual) > 0, label + ' length')
    errors = []
    for i, (x, y) in enumerate(zip(actual, expected)):
        require(math.isfinite(x) and math.isfinite(y) and
                math.isclose(x, y, rel_tol=2e-9, abs_tol=2e-11),
                f'{label} field {i} differs, Java {x}, original {y}')
        errors.append(abs(x - y))
    return dict(fields=len(actual), max_abs=max(errors))


def compare(path, stand, nblocks):
    result = path / 'native'
    names = [r['trait'] for r in read(path / 'traits.tsv')]
    pairs = [x + ':' + y for i, x in enumerate(names) for y in names[i:]]
    stats = read(result / 'pairs.tsv')
    require([r['id'] for r in stats] == pairs, 'pair order')
    fields = {}
    for key in ['S', 'I', 'V', 'm', 'N'] + (['S_Stand', 'V_Stand'] if stand else []):
        expect = [float(x) for x in (path / (key + '.txt')).read_text().split()]
        if key in ('m', 'N'):
            values = [float(row[key.upper()]) for row in stats]
            if key == 'm':
                require(all(v == expect[0] for v in values), 'M total')
                values = values[:1]
        else:
            rows = read(result / (key + '.tsv'))
            labels = pairs if key.startswith('V') else names
            require([r['id'] for r in rows] == labels and list(rows[0]) == ['id'] + labels,
                    key + ' label order')
            values = [float(r[l]) for r in rows for l in labels]
        fields[key] = check_values(path.name + '/' + key, values, expect)
    deletes = read(result / 'blocks.tsv')
    b = (len(names)+1)*(len(names)+2)//2 + 1 if len(names) > 18 else nblocks
    require(len(deletes) == len(pairs) * b, 'block count')
    for i, row in enumerate(stats):
        group = deletes[b*i:b*(i+1)]
        require(all(d['id'] == pairs[i] and int(d['block']) == j+1 for j, d in enumerate(group)),
                'block keys')
        require(sum(int(d['snps']) for d in group) == int(row['snps']), 'block partition')
        x = [float(d['delete_intercept']) for d in group]
        se = math.sqrt((b-1)/b * sum((d - sum(x)/b)**2 for d in x))
        check_values('intercept standard error', [se], [float(row['intercept_se'])])
    if path.name == 'common':
        require(len(set(r['snps'] for r in stats)) == 1 and
                len({(d['first_snp'], d['last_snp']) for d in deletes}) == b, 'common SNP boundaries')
    if path.name == 'unequal':
        require(len(set(r['snps'] for r in stats)) > 1, 'unequal SNP panels expected')
    return dict(fields=fields, pairs=len(stats), blocks=b, deletions=len(deletes),
                counts=[int(r['snps']) for r in stats[:10]],
                flips=sum(int(r['flips']) for r in stats), tables=hashes(result))


def hashes(folder):
    return {p.name: digest(p) for p in sorted(folder.glob('*.tsv'))}


CASES = {
    'baseline': ('ALL', True, 40, True, 100),
    'unequal': ('ALL', False, 37, True, 'NA'),
    'common': ('ALL', True, 43, True, 100),
    'odd': ('ODD', True, 34, False, 90),
    'even': ('EVEN', False, 27, True, 80),
    'subset': ('4,1', True, 31, True, 100),
    'many': ('ALL', False, 17, False, 100),
    'prevalence': ('ALL', False, 200, False, 'NA'),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('java', 'jar', 'rscript', 'source', 'out'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--library', type=Path, action='append', default=[])
    args = p.parse_args()
    root = args.out.resolve()
    for f in [args.jar, args.java, args.rscript, PROFILE, EXAMPLE]:
        if not f.is_file():
            raise FileNotFoundError(f)
    src = args.source.resolve()
    profile = json.loads(PROFILE.read_text())['upstream']
    for name in ('ldsc.R', 'utils.R'):
        require(digest(src / name) == profile['source_files']['R/' + name]['sha256'],
                'Restore the original R/' + name + ' from ' + profile['commit'])
    root.mkdir()
    subprocess.run([sys.executable, '-B', EXAMPLE, '--runtime', src, '--out', root / 'example'], check=True)
    for name, settings in CASES.items():
        setup(root, name, *settings)
    (root / 'cases.txt').write_text(''.join(k+'\n' for k in CASES))
    (root / 'reference.R').write_text(R_CODE)
    subprocess.run([args.rscript.resolve(), '--vanilla', 'reference.R', src,
                    *[lib.resolve() for lib in args.library]], cwd=root, check=True,
                   env=dict(os.environ, OPENBLAS_NUM_THREADS='1'))
    cmd = [args.java.resolve(), '-Dstdout.encoding=UTF-8', '-jar', args.jar.resolve(), 'genomicsem-tools']

    def run(dest, params, code=0):
        proc = subprocess.run([*cmd, *params, '--out', dest], cwd=root, capture_output=True)
        require(proc.returncode == code, f'{dest}: {proc.returncode} {proc.stderr.decode(errors="replace")}')
        require(json.loads((dest / 'analysis-status.json').read_text())['exit_code'] == code, 'status')
        warnings = (dest / 'WARNINGS.md').read_text(encoding='utf8')
        if code:
            require(not hashes(dest) and ('SKIP3' if code == 3 else 'FAIL2') in warnings, 'failed result')

    results = {}
    for name, (select, separate, blocks, stand, threshold) in CASES.items():
        folder = root / name
        flags = ['ldsc', '--traits', folder / 'traits.tsv', '--ld', 'example/ld',
                 '--chr', '4', '--select', select, '--blocks', str(blocks),
                 '--stand', str(stand).lower()]
        if threshold != 'NA':
            flags.extend(['--chisq-max', str(threshold)])
        if separate:
            flags.extend(['--wld', 'example/wld'])
        if name == 'common':
            flags.extend(['--intersection', 'common'])
        run(folder / 'native', flags)
        results[name] = compare(folder, stand, blocks)
    panel = root / 'baseline/native'
    run(root / 'conditional', ['conditional', '--first', 'T1', '--second', 'T2',
                               '--covariance', panel / 'S.tsv', '--sampling', panel / 'V.tsv'])
    downstream = read(root / 'conditional/estimates.tsv')
    require(len(downstream) and any(r['se'] != 'NA' for r in downstream), 'no downstream inference')
    trait_file = root / 'baseline/traits.tsv'
    bad = {'missing-traits': (3, ['--traits', 'missing']),
           'missing-weights': (3, ['--traits', trait_file, '--wld', 'missing']),
           'repeated-chr': (2, ['--traits', trait_file, '--select', '2,2']),
           'bad-cutoff': (2, ['--traits', trait_file, '--chisq-max', '0']),
           'few-snps': (2, ['--traits', trait_file, '--blocks', '5000']),
           'bad-intersection': (2, ['--traits', trait_file, '--intersection', 'union'])}
    for name, (code, flags) in bad.items():
        run(root / name, ['ldsc', '--ld', 'example/ld', '--chr', '4', *flags], code)
    report = dict(cases=results, negative={k: v[0] for k, v in bad.items()},
                  conditional_rows=len(downstream), conditional_files=hashes(root / 'conditional'),
                  generator_sha256=digest(EXAMPLE), verifier_sha256=digest(Path(__file__)),
                  original_commit=profile['commit'])
    (root / 'comparison.json').write_text(json.dumps(report, indent=2) + '\n')
    print('All original R and native matrix comparisons passed.')


if __name__ == '__main__':
    try:
        main()
    except FileNotFoundError as e:
        print('SKIP3. Supply the missing local prerequisite and retry in a fresh directory.', e,
                            file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.CalledProcessError) as e:
        print('FAIL2. No validated comparison. Review the inputs and diagnostics before retrying.', e, file=sys.stderr)
        sys.exit(2)
