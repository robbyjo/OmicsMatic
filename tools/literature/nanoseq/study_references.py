"""Restore, or generation-pin and fully read back, original public NanoSeq paper inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = 'gs://fhs-data/joehanes/omicsmatic/references/nanoseq/study-v1/'
P036 = 'e7bbb9e48c41ddec2a87db557f1d937bfd6d5042'
P111 = '97eead8297cbe6b16970ec5546af205aa6d8534c'
P111_SELECTION = 'b433dfb9a835c82263b55c29d4824c7b9b21657b'
P036_REPO = 'oriolpich/normal_tissues_nature_2025'


def urls():
    papers = {}
    for paper, pmc, stem, items in [
        ('P036', 'PMC13190248', '41586_2025_9792', [(1, 'pdf'), (3, 'xlsx')]),
        ('P111', 'PMC13649571', '41588_2026_2738', [(1, 'pdf'), (4, 'xlsx'), (5, 'xlsx'),
                                                      (11, 'xlsx'), (12, 'xlsx'), (13, 'xlsx')])]:
        for number, ext in items:
            name = '%s-MOESM%d.%s' % (paper, number, ext)
            papers[name] = 'https://pmc-oa-opendata.s3.amazonaws.com/%s.1/%s_MOESM%d_ESM.%s' % (pmc, stem, number, ext)
    papers['P111-article.pdf'] = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/PMC13649571.1.pdf'
    for name, suffix in [('P036-notebook.ipynb', 'src/analyses/suppnote/suppnote.ipynb'),
                         ('P036-note.md', 'src/analyses/suppnote/README.md'),
                         ('P036-spectrum.py', 'src/utils/signature_functions.py')]:
        papers[name] = 'https://raw.githubusercontent.com/%s/%s/%s' % (P036_REPO, P036, suffix)
    for name, repo, commit in [('P036-tree.json', P036_REPO, P036),
                               ('P111-tree.json', 'PHJonesGroup/Fowler_etal_code', P111),
                               ('P111-selection-tree.json', 'shorthouse-lab/fowler_selection', P111_SELECTION)]:
        papers[name] = 'https://api.github.com/repos/%s/git/trees/%s?recursive=1' % (repo, commit)
    return papers


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--download-missing', action='store_true')
    a = p.parse_args()
    refs = urls()
    def pin(name):
        file = a.sources / name
        if not file.exists() and a.download_missing:
            with urllib.request.urlopen(refs[name], timeout=120) as source:
                payload = source.read()
            with file.open('xb') as out:
                out.write(payload)
        values = dict(name=name, source=refs[name], bytes=file.stat().st_size,
                      sha256=hashlib.sha256(file.read_bytes()).hexdigest())
        return mirror_original(file, name, values, PREFIX)
    with ThreadPoolExecutor(max_workers=5) as pool:
        objects = list(pool.map(pin, sorted(refs)))
    with a.out.open('x') as fp:
        json.dump(dict(schema_version=1, status='PASS', prefix=PREFIX, objects=objects,
                       total_bytes=sum(v['bytes'] for v in objects)), fp, indent=2)
        fp.write('\n')


if __name__ == '__main__':
    main()
