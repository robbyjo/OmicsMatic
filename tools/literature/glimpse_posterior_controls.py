"""Whole original GT/GP association, independent bcftools and HTSlib CSI controls.

No imputation-family credit, author data reproduction or biological validation.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time

ACTION = ('COMPONENT CONTROLS ONLY. The complete imputation adapter is unfinished. '
          'Original legacy GP Number=3 and Float32 payloads remain unchanged; no '
          'probability normalization or genotype repair is permitted. SKIP3 means '
          'a prerequisite is missing or forbidden: supply the exact pinned original '
          'outputs and public tools on a permitted Linux host and skip dependent '
          'analysis. FAIL2 means integrity, capacity, process or comparison failure: '
          'inspect FAILURE.json and command logs, correct the cause, retry in a NEW '
          'path. Keep local WSL disabled.')


class Unavailable(Exception):
    pass


def pin(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        while data := stream.read(1048576):
            digest.update(data)
    return dict(bytes=path.stat().st_size, sha256=digest.hexdigest())


def read(path):
    return json.loads(path.read_bytes())


def write(path, data):
    with path.open('x', encoding='utf8') as stream:
        json.dump(data, stream, indent=2, sort_keys=True)
        stream.write('\n')


def main(args):
    root = args.out.resolve()
    root.mkdir()
    args.created_output = True
    (root / 'WARNINGS.md').write_text('INCOMPLETE COMPONENT CONTROLS\n\n' + ACTION + '\n', encoding='utf8')
    commands = root / 'commands'
    commands.mkdir()
    history = []
    started = time.monotonic()

    def run(label, argv):
        remaining = 1800 - (time.monotonic() - started)
        assert remaining > 0, 'Whole component control wall capacity exceeded'
        number = len(history)
        out = commands / f'{number:04d}-{label}.stdout'
        err = commands / f'{number:04d}-{label}.stderr'
        argv = [str(a) for a in argv]
        with out.open('xb') as outf, err.open('xb') as errf:
            proc = subprocess.Popen(argv, cwd=root, stdout=outf, stderr=errf,
                                    start_new_session=True, env=dict(os.environ, LC_ALL='C', LANG='C'))
            try:
                code = proc.wait(timeout=min(900, remaining))
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGTERM)
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                raise
        entry = dict(label=label, command=argv, exit_code=code,
                     stdout=str(out.relative_to(root)), stderr=str(err.relative_to(root)))
        history.append(entry)
        write(commands / f'{number:04d}-{label}.json', entry)
        assert code == 0, (label, code, err.read_text(errors='replace')[-3000:])
        return out

    def java(driver, label, *arguments):
        return run(label, [args.java, '-Xmx2g', '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
                           'org.jlinalg.cli.' + driver, *arguments])

    if not sys.platform.startswith('linux'):
        raise Unavailable('Original bcftools comparison requires an authorized Linux host')
    if not shutil.which('bcftools'):
        raise Unavailable('Install public bcftools/HTSlib on the authorized Linux host')
    expected = read(args.identities)
    before = {}
    for item in expected['windows_complete_original_csi_checks']:
        folder = args.original1 if item['edition'] == '1.1.1' else args.original2
        bcf = folder / ('original-' + item['stage'] + '.bcf')
        csi = Path(str(bcf) + '.csi')
        if not bcf.is_file() or not csi.is_file():
            raise Unavailable('Supply original baseline run 46496083105 complete ' + str(bcf))
        assert pin(bcf)['sha256'] == item['bcf_sha256'] and pin(csi)['sha256'] == item['csi_sha256']
        before[str(bcf)] = pin(bcf)
        before[str(csi)] = pin(csi)
        java('GlimpseCsiProbe', 'whole-original-' + item['edition'] + '-' + item['stage'],
             bcf, csi, root / ('CSI-' + item['edition'] + '-' + item['stage'] + '.json'))
    version = run('original-bcftools-version', ['bcftools', '--version']).read_text()
    if not version.startswith('bcftools 1.13\n'):
        raise Unavailable('This comparison pins Ubuntu22 bcftools 1.13; supply that original version without substitution')
    phased = args.original1 / 'original-sampled.bcf'
    ligated = args.original1 / 'original-ligated.bcf'
    native = root / 'native-associated.bcf'
    upstream = root / 'original-bcftools-associated.bcf'
    java('GlimpsePosteriorsProbe', 'native-complete-association', '--associate', phased, str(phased) + '.csi', ligated,
         str(ligated) + '.csi', native, str(native) + '.csi', root / 'ASSOCIATION.json')
    run('original-bcftools-annotate', ['bcftools', 'annotate', '-a', ligated, '-c', 'FORMAT/GP', phased, '-Ob', '-o', upstream])
    run('original-index-associated', ['bcftools', 'index', upstream])
    java('GlimpsePosteriorsProbe', 'whole-original-annotate-comparison', '--compare', native, str(native) + '.csi', upstream,
         str(upstream) + '.csi', root / 'ORIGINAL-ANNOTATE-COMPARISON.json')
    java('GlimpseBcfProbe', 'whole-native-associated-witness', native, root / 'NATIVE-BCF.json')
    header = run('read-complete-native-header', ['bcftools', 'view', '--header-only', '--no-version', native]).read_text()
    match = re.search(r'^##contig=<ID=chr22,length=(\d+)[,>]', header, flags=re.M)
    assert re.search(r'^##contig=<ID=chr22[,>]', header, flags=re.M), 'Require the original literal contig declaration'
    # GLIMPSE1 emits a contig ID without length. Cover every representable
    # BCF coordinate rather than injecting a length or cropping to observed sites.
    coordinate_end = int(match[1]) if match else 2147483647
    coordinate_domain = 'explicit original header length' if match else 'complete supported positive BCF Int32 coordinate domain; original length undeclared'
    region_paths = [root / 'even.tsv', root / 'odd.tsv']
    regions = [[], []]
    window = 100000
    for number, first in enumerate(range(1, coordinate_end + 1, window)):
        regions[number % 2].append(f'chr22\t{first}\t{min(coordinate_end, first + window - 1)}\n')
    partitions = []
    for number in range(2):
        region_paths[number].write_text(''.join(regions[number]), encoding='ascii')
        output = root / f'partition-{number}.bcf'
        run('original-query-partition-' + str(number), ['bcftools', 'view', '--no-version', '-R', region_paths[number], '-Ob', '-o', output, native])
        run('original-index-partition-' + str(number), ['bcftools', 'index', output])
        partitions += [output, str(output) + '.csi']
    java('GlimpsePosteriorsProbe', 'every-original-record-through-native-index', '--partition', native,
         str(native) + '.csi', *partitions, window, root / 'WHOLE-INDEX-PARTITIONS.json')
    # Independent HTSlib creates the long-span fixture; native code only indexes it.
    vcf = root / 'long-span.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n##contig=<ID=empty,length=100>\n'
                   '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                   '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   'chr1\t10\tSPAN\tA\t<DEL>\t.\tPASS\tEND=50010\n'
                   'chr1\t20001\tINNER\tA\tC\t.\tPASS\t.\n'
                   'chr1\t80000\tAFTER\tA\tG\t.\tPASS\t.\n', encoding='ascii')
    span = root / 'long-span.bcf'
    run('original-build-long-span-bcf', ['bcftools', 'view', '--no-version', '-Ob', '-o', span, vcf])
    java('GlimpsePosteriorsProbe', 'native-index-long-span', '--index', span, str(span) + '.csi', root / 'LONG-SPAN-INDEX.json')
    cases = [('chr1:30000-30000', ['SPAN']), ('chr1:20001-20001', ['SPAN', 'INNER']),
             ('chr1:70000-70000', []), ('chr1:80000-80000', ['AFTER']), ('empty:1-100', [])]
    for number, (region, ids) in enumerate(cases):
        observed = run('original-overlap-query-' + str(number), ['bcftools', 'query', '-r', region, '-f', '%ID\n', span]).read_text().splitlines()
        assert observed == ids, (region, observed, ids)
    for name, identity in before.items():
        assert pin(Path(name)) == identity, 'Original input changed: ' + name
    association = read(root / 'ASSOCIATION.json')
    assert association['records'] == 929834 and association['complete']
    assert read(root / 'ORIGINAL-ANNOTATE-COMPARISON.json')['records'] == 929834
    assert read(root / 'WHOLE-INDEX-PARTITIONS.json')['records'] == 929834
    result = dict(status='PASS_WHOLE_ORIGINAL_POSTERIOR_ASSOCIATION_COMPONENT', original_run=46496083105,
                  producing_jar=pin(args.jar), original_inputs=before, commands=history, bcftools_version=version,
                  association=association, original_annotate_comparison=read(root / 'ORIGINAL-ANNOTATE-COMPARISON.json'),
                  complete_index_partition=read(root / 'WHOLE-INDEX-PARTITIONS.json'),
                  index_partition_coordinate_end=coordinate_end, index_partition_coordinate_domain=coordinate_domain,
                  original_long_span_overlap_queries=cases, imputation_adapter_qualified=False,
                  author_recipe_reproduced=False, biological_accuracy_proven=False, catalog_credit=0)
    # These are disposable software-control outputs, not user study results.
    removed = []
    for item in list(root.glob('*.bcf')) + list(root.glob('*.bcf.csi')) + region_paths + [vcf]:
        assert item.parent == root and item.is_file() and not item.is_symlink()
        removed.append(dict(name=item.name, bytes=item.stat().st_size))
        item.unlink()
    result['software_temporary_output_cleanup'] = removed
    (root / 'WARNINGS.md').write_text('PASS: POSTERIOR ASSOCIATION COMPONENT ONLY\n\n' + ACTION + '\n', encoding='utf8')
    write(root / 'COMPLETED.json', result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ['original1', 'original2', 'jar', 'java', 'probe-classes', 'identities', 'out']:
        parser.add_argument('--' + option, required=True, type=Path)
    arguments = parser.parse_args()
    arguments.created_output = False
    try:
        main(arguments)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        if arguments.created_output:
            write(arguments.out / 'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2',
                  error=str(error), error_class=type(error).__name__, required_action=ACTION))
        print(ACTION + '\n' + str(error), file=sys.stderr)
        sys.exit(code)
