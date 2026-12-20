# SPDX-License-Identifier: GPL-3.0-or-later
"""P054 numeric checks. Needs Python 3.11+, NumPy, Java, R and data.table."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oracle


def checksum(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def extract(archive, dest):
    """Read numerical files and marker metadata. Never extract arbitrary archive paths."""
    allowed = {'merged.singlem.condensed_otu_gtdbr220_srMFD.csv', 'merged.singlem.condensed_otu_gtdbr220.csv',
               'merged_singlem_appraise.txt', 'merged_readfrac_gtdbr220.tsv'}
    panel = {}
    with tarfile.open(archive, 'r|gz') as files:
        for entry in files:
            if not entry.isfile():
                continue
            name = Path(entry.name).name
            src = files.extractfile(entry)
            if name.endswith('.smpkg.tar.gz'):
                with tarfile.open(fileobj=src, mode='r|gz') as packages:
                    for item in packages:
                        if item.isfile() and item.name.endswith('.spkg/CONTENTS.json'):
                            record = json.load(packages.extractfile(item))
                            key = Path(record['graftm_package_path']).name
                            assert key not in panel
                            panel[key] = record['target_domains']
                        elif item.isfile() and item.name.endswith('.smpkg/CONTENTS.json'):
                            meta = json.load(packages.extractfile(item))
            elif name in allowed:
                with (dest / name).open('xb') as output:
                    shutil.copyfileobj(src, output, 2**20)
                allowed.remove(name)
    assert not allowed and len(panel) == 59, (allowed, len(panel))
    return panel, meta


def study(java, jar, numeric, lab, work):
    with lab.open(encoding='utf-8-sig') as f:
        all_samples = list(csv.DictReader(f, delimiter='\t'))
    named = [r for r in all_samples if r['internal_name']]
    assert len(named) == 10684 and len({r['internal_name'] for r in named}) == 10684
    sheet = work / 'samples.tsv'
    with sheet.open('x', encoding='utf-8', newline='') as f:
        f.write("flat_name\tafter_total_bases\n")
        for row in named:
            name, bases = row['internal_name'], row['after_total_bases']
            assert name.endswith('.fastq.gz') and bases.isdigit()
            f.write(name.removesuffix('.fastq.gz') + '\t' + bases + '\n')
    for key, args in [
        ('recovery', ['recovery', '--appraisal', numeric / 'merged_singlem_appraise.txt']),
        ('gtdb', ['known', '--profiles', numeric / 'merged.singlem.condensed_otu_gtdbr220.csv', '--samples', sheet]),
        ('expanded', ['known', '--profiles', numeric / 'merged.singlem.condensed_otu_gtdbr220_srMFD.csv', '--samples', sheet])
    ]:
        target = work / key
        subprocess.run([java, '-Xmx1500m', '-jar', jar, 'singlem', *args, '--out', target, '--no-config', '--no-log'],
                       check=True, cwd=work)
        assert json.loads((target / 'analysis-status.json').read_bytes()) == {'status': 'completed', 'exit_code': 0}
        print(key, (target / 'summary.tsv').read_text(encoding='utf8'), flush=True)


def audit_metadata(lab, supp, numeric):
    with supp.open(encoding='utf-8-sig') as f:
        next(f)
        supplement = {r['fieldsample_barcode']: r for r in csv.DictReader(f, delimiter=';')}
    with lab.open(encoding='utf-8-sig') as f:
        records = list(csv.DictReader(f, delimiter='\t'))
    assert len(supplement) == len(records) == len({r['fieldsample_barcode'] for r in records}) == 10875
    differences = {}
    for labrow in records:
        code = labrow['fieldsample_barcode']
        fields = [k for k in ['internal_name', 'after_total_bases'] if labrow[k] != supplement[code][k]]
        if fields:
            differences[code] = fields
    assert len(differences) == 8 and sum('after_total_bases' in v for v in differences.values()) == 7
    bases = {r['internal_name'].removesuffix('.fastq.gz'): r['after_total_bases']
             for r in records if r['internal_name']}
    with (numeric / 'merged_readfrac_gtdbr220.tsv').open(encoding='utf8') as f:
        lengths = {r['sample']: r['metagenome_size'] for r in csv.DictReader(f, delimiter='\t')}
    common = lengths.keys() & bases.keys()
    mismatches = sorted(s for s in common if lengths[s] != bases[s])
    assert len(common) == 10489 and len(mismatches) == 2
    return dict(differing_fields_by_barcode=differences, matched_lengths=len(common) - len(mismatches),
                other_read_fraction_sizes=mismatches, used_for_filter='laboratory after_total_bases')


def summaries(work):
    results = {}
    for key in ('recovery', 'gtdb', 'expanded'):
        folder = work / key
        with (folder / 'summary.tsv').open(encoding='utf8') as f:
            d = dict(list(csv.reader(f, delimiter='\t'))[1:])
        results[key] = dict(summary=d, sha256={f.name: checksum(f) for f in sorted(folder.glob('*.tsv'))})
    return results


def run(args, tmp):
    pins = json.loads((HERE / 'sources.json').read_bytes())
    for key in ('archive', 'wheel', 'laboratory', 'supplement'):
        assert checksum(getattr(args, key)) == pins[key]['sha256'], key
    markers = HERE / 'markers.tsv'
    assert checksum(markers) == pins['ordered_panel_sha256']
    numeric = tmp / 'numeric'
    numeric.mkdir()
    panel, meta = extract(args.archive, numeric)
    assert {p.name: checksum(p) for p in numeric.iterdir()} == pins['archive']['members']
    order = [k.removesuffix('.spkg') for k in meta['singlem_packages']]
    assert set(order) == set(panel) and len(order) == 59
    expected = 'marker\tdomain\n' + ''.join(f'{k}\td__{d}\n' for k in order for d in panel[k])
    assert markers.read_text(encoding='utf8') == expected
    metadata = audit_metadata(args.laboratory, args.supplement, numeric)
    for d in ('py', 'r', 'actual'):
        (tmp / d).mkdir()
    appraise = oracle.check(args.java, args.jar, args.wheel, markers, tmp / 'py')
    assert appraise['status'] == 'verified' and appraise['compared_rows'] == 48

    def reference(name, *params):
        command = [args.rscript, '--vanilla', HERE / name, *params]
        return subprocess.check_output(command, text=True, cwd=tmp).strip().splitlines()

    synthetic = reference('reference.R', args.java, args.jar, tmp / 'r')
    assert synthetic[-1].startswith('PASS.')
    study(args.java, args.jar, numeric, args.laboratory, tmp / 'actual')
    errors = reference('study.R', numeric, args.laboratory, tmp / 'actual')
    assert [s.split()[0] for s in errors] == ['recovery', 'gtdb', 'expanded']
    return dict(status='verified', jar_sha256=checksum(args.jar), verifiers={
        n: checksum(HERE / n) for n in ('verify.py', 'oracle.py', 'study.R', 'reference.R', 'sources.json')},
        metadata=metadata, appraisal=appraise, controls=synthetic, study=summaries(tmp / 'actual'),
        r_comparison=[s.split() for s in errors])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions. Run without -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('java', 'jar', 'rscript', 'wheel', 'archive', 'laboratory', 'supplement', 'out'):
        parser.add_argument('--' + key, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit('Supply a new output file.')
    with tempfile.TemporaryDirectory(prefix='p054-numeric-') as directory:
        report = run(args, Path(directory))
    with args.out.open('x', encoding='utf-8') as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
        f.write('\n')
