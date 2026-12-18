"""Compare original and packaged execution on existing Klf1 software controls.

Use in a private Linux scratch directory with the prepared suites. The output
directory contains upstream reports and should be kept private.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def motifs(xml, modern):
    tree = ET.parse(xml)
    hold = modern and int(tree.find('model/test_positives').get('count')) > 0
    result = []
    for node in tree.findall('motifs/motif'):
        key = 'test_' if modern else ''
        p, e = ('NA', 'NA') if modern and not hold else (
            node.attrib[key + 'pvalue'], node.attrib[key + 'evalue'])
        result.append((node.get('id'), node.get('width' if modern else 'length'), p, e))
    return result


def main(a):
    old, new, jar = (p.resolve(strict=True) for p in (a.old, a.new, a.jar))
    require(sha(a.archive) == '49ff80f842b59d328588acfcd1d15bf94c55fed661d22b0f95f37430cc363a06',
            'Use the pinned 4.12.0 source archive')
    d = a.out.absolute()
    d.mkdir(mode=0o700)
    with tarfile.open(a.archive) as tar:
        def source(name):
            return tar.extractfile('meme_4.12.0/tests/' + name).read()
        fasta = source('common/Klf1-200.s').decode('ascii')
        (d/'db.meme').write_bytes(source('meme-chip/JASPAR_CORE_2014_vertebrates.meme'))
    records = [(r.splitlines()[0].split()[0], ''.join(r.splitlines()[1:]).upper())
               for r in fasta.split('>')[1:]]
    require(len(records) == 200 and all(len(s) == 500 for _, s in records), 'Unexpected control records')
    for name, group, start in [('primary', records[:100], 150), ('control', records[100:], 0)]:
        (d/(name+'.fa')).write_text(''.join('>'+k+'\n'+s[start:start+200]+'\n' for k, s in group))
    env = dict(os.environ, PYTHONHASHSEED='0', LC_ALL='C', OMP_NUM_THREADS='1')

    def call(label, *cmd):
        with (d/(label+'.log')).open('xb') as log:
            subprocess.run(cmd, env=env, cwd=d, check=True, timeout=900, stdout=log, stderr=subprocess.STDOUT)

    def adapter(name, *flags):
        call(name, a.java, '-XX:ActiveProcessorCount=2', '-jar', jar, 'chip-motifs', name,
             '--runtime', new if name == 'streme' else old, *flags, '--out', name, '--no-config')
        state = json.loads((d/name/'analysis-status.json').read_text())
        require(state['exit_code'] == 0 and state['status'] in ('completed', 'NO_RESULT'), name)
        return state['status']

    call('bg', old/'bin/fasta-get-markov', '-m', '0', 'control.fa', 'background.bfile')
    common = ['--primary', 'primary.fa', '--control', 'control.fa']
    call('original-chip', old/'bin/meme-chip', '-oc', 'original-chip', '-neg', 'control.fa',
         '-bfile', 'background.bfile', '-db', 'db.meme', '-nmeme', '600', '-meme-mod', 'zoops',
         '-meme-minw', '6', '-meme-maxw', '18', '-meme-maxsize', '50000000',
         '-dreme-e', '0.00001', '-dreme-m', '20', 'primary.fa')
    status = {'chip': adapter('chip', *common, '--database', 'db.meme', '--background', 'background.bfile')}
    same = {}
    for path in ['summary.tsv', 'seqs-centered', 'control-centered']:
        same[path] = sha(d/'original-chip'/path)
        require(same[path] == sha(d/'chip/reports'/path), 'Pipeline mismatch in '+path)
    pos, neg = 'original-chip/seqs-centered', 'original-chip/control-centered'
    call('original-dreme', old/'bin/dreme', '-v', '1', '-oc', 'original-dreme', '-png', '-dna',
         '-p', pos, '-n', neg, '-e', '0.00001', '-m', '20')
    status['dreme'] = adapter('dreme', '--primary', pos, '--control', neg)
    call('original-streme', new/'bin/streme', '--p', 'primary.fa', '--n', 'control.fa',
         '--dna', '--minw', '8', '--maxw', '15', '--oc', 'original-streme')
    status['streme'] = adapter('streme', *common, '--minw', '8', '--maxw', '15')
    with tarfile.open(a.archive) as tar:
        for dest, suffix in [('peak.fa', ''), ('shuffled.fa', '-shuffled')]:
            (d/dest).write_bytes(source('common/Klf1-200-100'+suffix+'.s'))
    call('original-positive', old/'bin/dreme', '-v', '1', '-oc', 'original-positive', '-png',
         '-dna', '-p', 'peak.fa', '-n', 'shuffled.fa', '-e', '0.00001', '-m', '20')
    call('positive', a.java, '-XX:ActiveProcessorCount=2', '-jar', jar, 'chip-motifs', 'dreme',
         '--runtime', old, '--primary', 'peak.fa', '--control', 'shuffled.fa', '--out', 'positive', '--no-config')
    status['positive'] = json.loads((d/'positive/analysis-status.json').read_text())['status']
    require(status['positive'] == 'completed', 'Expected nonempty DREME control')
    counts = {}
    for tool, path, orig in [('chip', 'dreme_out/dreme.xml', 'original-chip'),
                             ('dreme', 'dreme.xml', 'original-dreme'),
                             ('positive', 'dreme.xml', 'original-positive'),
                             ('streme', 'streme.xml', 'original-streme')]:
        ref = motifs(d/orig/path, tool == 'streme')
        xml = motifs(d/tool/'reports'/path, tool == 'streme')
        with (d/tool/'motifs.tsv').open() as f:
            table = [(r['motif_id'], r['width'], r['pvalue'], r['evalue'])
                     for r in csv.DictReader(f, delimiter='\t')]
        require(ref == xml == table, 'XML and TSV disagree for '+tool)
        if tool != 'chip':
            require((status[tool] == 'NO_RESULT') == (len(xml) == 0), 'Wrong empty status')
        counts[tool] = len(xml)
    result = dict(jar_sha256=sha(jar), verifier_sha256=sha(Path(__file__)),
                  scope='Klf1 controls only. Chip count is its DREME stage.',
                  status=status, motif_counts=counts, identical_sha256=same,
                  inputs={k: sha(d/k) for k in ['primary.fa', 'control.fa', 'db.meme', 'background.bfile',
                                                  'peak.fa', 'shuffled.fa']})
    (d/'comparison.json').write_text(json.dumps(result, indent=2)+'\n')
    print(status, counts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['jar', 'old', 'new', 'archive', 'out']:
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--java', default='java')
    os.umask(0o077)
    try:
        main(parser.parse_args())
    except (FileNotFoundError, PermissionError) as exc:
        print('SKIP3. Restore prerequisites if allowed, otherwise skip.', exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ET.ParseError, subprocess.SubprocessError) as exc:
        print('FAIL2. Inspect private comparison logs and input versions.', exc, file=sys.stderr)
        sys.exit(2)
