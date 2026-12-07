"""Replay the original authors' public ADMIXTOOLS examples directly or through the CLI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

RELEASES = ('2017-06-12', '5.1', '7.0.1')
CASES = {
    'd': ('qpDstat', 'allmap', 'list_qpDstat1', {}),
    'f4': ('qpDstat', 'allmap', 'list_qpDstat1', {'f4mode': 'YES', 'printsd': 'YES'}),
    'f3': ('qp3Pop', 'allmap', 'list_qp3Pop', {}),
    'adm': ('qpAdm', 'qpdata', None, {'seed': '101'}),
    'wave': ('qpWave', 'qpdata', None, {}),
    'graph': ('qpGraph', 'sim1', None, {'outpop': 'Out', 'blgsize': '0.005',
                                        'lsqmode': 'YES', 'diag': '0.0001', 'hires': 'YES', 'seed': '101'}),
}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(case, release, args):
    executable, matrix, pop_file, settings = CASES[case]
    dst = args.out / release / case
    dst.mkdir(parents=True, exist_ok=False)
    params = {key: str(args.data / (matrix + '.' + ext)) for key, ext in
              [('genotypename', 'geno'), ('snpname', 'snp'), ('indivname', 'ind')]}
    opts = []
    if pop_file:
        params['popfilename'] = str(args.source / 'examples' / pop_file)
        opts += ['--populations', params['popfilename']]
    if case in ('adm', 'wave'):
        for key, flag, name in [('popleft', '--left', 'left1'), ('popright', '--right', 'right1')]:
            params[key] = str(args.source / 'examples' / name)
            opts.extend([flag, params[key]])
    params.update(settings)
    graph = args.source / 'examples.qpGraph' / 'gr1x'
    if case == 'graph':
        opts.extend(['--graph', str(graph)])
    if args.jar:
        cmd = [args.java, '-XX:ActiveProcessorCount=2', '-Xmx1g', '-jar', str(args.jar),
               'admixtools', executable.lower() + '-original', '--release', release,
               '--runtime-dir', str(args.runtime / release / 'bin'),
               '--geno', params['genotypename'], '--snp', params['snpname'], '--ind', params['indivname'], *opts]
        for key, value in settings.items():
            cmd.extend(['--' + key, 'true' if value == 'YES' else value])
        cmd.extend(['--out', str(dst / 'package')])
    else:
        par = dst / 'params'
        par.write_text(''.join(f'{k}: {v}\n' for k, v in params.items()))
        cmd = [str(args.runtime / release / 'bin' / executable), '-p', str(par)]
        if case == 'graph':
            cmd += ['-g', str(graph), '-o', 'graph.txt', '-d', 'graph.dot']
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', LC_ALL='C')
    with (dst / 'report.txt').open('wb') as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, cwd=dst, check=False)
    return dict(release=release, case=case, exit_code=result.returncode)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('data', 'source', 'runtime', 'out'):
        p.add_argument('--' + key, required=True, type=Path)
    p.add_argument('--jar', type=Path)
    p.add_argument('--sha256')
    p.add_argument('--java', default='java')
    p.add_argument('--workers', type=int, default=3)
    args = p.parse_args()
    if args.jar and (not args.sha256 or sha(args.jar) != args.sha256):
        p.error('Packaged run requires the matching full producer SHA-256')
    for prop in ('source', 'data', 'runtime', 'out', 'jar'):
        value = getattr(args, prop)
        if value: setattr(args, prop, value.resolve())
    args.out.mkdir(parents=True, exist_ok=False)
    jobs = [(case, release) for release in RELEASES for case in CASES]
    with ThreadPoolExecutor(args.workers) as pool:
        result = list(pool.map(lambda row: run(*row, args), jobs))
    (args.out / 'runs.json').write_text(json.dumps(result, indent=2) + '\n')
    for row in result: print(row['release'], row['case'], row['exit_code'])
    if any(row['exit_code'] for row in result): raise SystemExit(1)


if __name__ == '__main__':
    main()
