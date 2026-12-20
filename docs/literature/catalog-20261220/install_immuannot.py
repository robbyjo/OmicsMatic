# SPDX-License-Identifier: GPL-3.0-or-later
"""Install Immuannot e8da19c, minimap2 2.17-r941 and the P247 human references privately.

Use Python 3.11+ on Linux x86-64. For an offline installation supply all three
archive paths. Missing archive options select downloads from the pinned sources.
The original Immuannot and minimap2 MIT licenses accompany the installed files.
"""
import argparse
import hashlib
import io
from pathlib import Path
import platform
import subprocess
import sys
import tarfile
import urllib.request


COMMIT = 'e8da19c10e3563bf5d7ffd35fd85fd01dbebd6d4'
ARCHIVES = {
    'source': ('https://codeload.github.com/YingZhou001/Immuannot/tar.gz/' + COMMIT,
               8491991, '409142458097a57384671ce8775da87677551797f90e6d471e93ea97aebe709c'),
    'minimap2': ('https://github.com/lh3/minimap2/releases/download/v2.17/minimap2-2.17_x64-linux.tar.bz2',
                 2100809, 'fe97310cf9abc165de2e17d41b68ee5a1003be3ff742179edef38fcf8a089a47'),
    'reference': ('https://zenodo.org/records/10948964/files/Data-2024Feb02.tar.gz?download=1',
                  9291981, '6f9b3e85196d0aabff87dcae73cf4a9759ec23e58ed6b71ab4ff2c55c00ffdbc'),
}
MANIFEST = 'ce4fe46775fe6b8bcbbd38a8da6daab9180439ec4bfffc1d72cd277e187a922c'
SCRIPTS = (
    'immuannot.sh', 'annot.IPD.sh', 'annot.C4.sh', 'annot.combine.sh',
    'searchTemplate.py', 'algntools.py', 'paftools.py', 'fastatools.py',
    'annotIPDallele.py', 'callC4Allele.py', 'callIPDallele.py', 'combine.py',
)
REFERENCE = (
    'C4.exon.fa.gz', 'alleles.csv.gz', 'alleles.gene.txt', 'gen.fa.gz',
    'genSeqcounts.txt', 'gene.black.list', 'gene.names.txt.gz',
)
GENES = """
HLA-A HLA-B HLA-C HLA-DMA HLA-DMB HLA-DOA HLA-DOB HLA-DPA1 HLA-DPA2 HLA-DPB1
HLA-DPB2 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DRA HLA-DRB1 HLA-DRB2 HLA-DRB3
HLA-DRB4 HLA-DRB5 HLA-DRB6 HLA-DRB7 HLA-DRB8 HLA-DRB9 HLA-E HLA-F HLA-G HLA-H
HLA-HFE HLA-J HLA-K HLA-L HLA-N HLA-P HLA-S HLA-T HLA-U HLA-V HLA-W HLA-Y
KIR2DL1 KIR2DL2 KIR2DL3 KIR2DL4 KIR2DL5A KIR2DL5B KIR2DP1 KIR2DS1 KIR2DS2
KIR2DS3 KIR2DS4 KIR2DS5 KIR3DL1 KIR3DL2 KIR3DL3 KIR3DP1 KIR3DS1 MICA MICB TAP1 TAP2
""".split()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def members(name, archive, root, files, target=''):
    """Only literal paths from the approved inventory can become output files."""
    url, expected, fingerprint = ARCHIVES[name]
    if archive is not None and not archive.is_file():
        raise OSError('Supply a readable --' + name + ' archive.')
    with (archive.open('rb') if archive is not None else urllib.request.urlopen(url, timeout=120)) as stream:
        payload = stream.read(expected + 1)
    if len(payload) != expected or digest(payload) != fingerprint:
        raise ValueError('Unexpected size or SHA-256 for --' + name + '. Verify the original archive.')
    wanted = {root + '/' + file: target + file for file in files}
    result = {}
    with tarfile.open(fileobj=io.BytesIO(payload), mode='r:*') as data:
        for member in data:
            if member.name not in wanted:
                continue
            dest = wanted[member.name]
            if dest in result or not member.isfile() or not 0 <= member.size <= 10 * 1024 * 1024:
                raise ValueError('Unexpected archive member ' + member.name)
            with data.extractfile(member) as stream:
                result[dest] = stream.read(member.size)
            if len(result[dest]) != member.size:
                raise ValueError('Incomplete archive member ' + member.name)
    if len(result) != len(wanted):
        raise ValueError('Incomplete ' + name + ' archive. Check the pinned release.')
    return result


def contents(args):
    source = ['LICENSE.txt', 'example/test.fa.gz'] + ['scripts/' + s for s in SCRIPTS]
    files = members('source', args.source, 'Immuannot-' + COMMIT, source)
    files.update(members('minimap2', args.minimap2, 'minimap2-2.17_x64-linux',
                         ['minimap2', 'LICENSE.txt'], 'bin/'))
    reference = list(REFERENCE) + ['CDSseq/' + gene + '.fa.gz' for gene in GENES]
    files.update(members('reference', args.reference, 'Data-2024Feb02', reference, 'reference/'))
    manifest = ''.join(f'{digest(files[name])}  {name}\n' for name in sorted(files)).encode('ascii')
    if len(files) != 85 or digest(manifest) != MANIFEST:
        raise ValueError('Unexpected installation inventory. Check all three pinned archives.')
    files['SHA256SUMS'] = manifest
    return files


def install(args):
    if sys.version_info < (3, 11) or platform.system() != 'Linux' or platform.machine() != 'x86_64':
        raise OSError('Use Python 3.11+ on Linux x86-64.')
    out = args.out.absolute()
    if out.exists() or out.is_symlink() or not out.parent.is_dir():
        raise ValueError('Choose a new --out directory under an existing private folder.')
    files = contents(args)
    created = []
    folders = []
    out.mkdir(mode=0o700)
    try:
        for name in ('bin', 'example', 'scripts', 'reference', 'reference/CDSseq'):
            folder = out / name
            folder.mkdir(mode=0o700)
            folders.append(folder)
        for name, payload in files.items():
            path = out / name
            with path.open('xb') as stream:
                created.append(path)
                stream.write(payload)
            path.chmod(0o700 if name == 'bin/minimap2' or name.endswith('.sh') else 0o600)
            if path.read_bytes() != payload:
                raise OSError('Readback failed for ' + name + '. Check the filesystem.')
        check = subprocess.run([out / 'bin/minimap2', '--version'], cwd=out, timeout=15,
                               stdin=subprocess.DEVNULL, capture_output=True,
                               env={'PATH': '/usr/bin:/bin', 'LC_ALL': 'C'})
        if check.returncode or check.stdout.strip() != b'2.17-r941':
            raise OSError('Cannot start minimap2 2.17-r941. Check platform and executable permissions.')
    except BaseException:
        for path in created:
            path.unlink()
        for folder in reversed(folders):
            folder.rmdir()
        out.rmdir()
        raise
    print('Verified Immuannot e8da19c with minimap2 2.17-r941 and Data-2024Feb02 in', out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True, help='New private runtime directory')
    for key, (source_url, _, _) in ARCHIVES.items():
        parser.add_argument('--' + key, type=Path, help='Offline archive for ' + source_url)
    try:
        install(parser.parse_args())
    except (ValueError, tarfile.TarError) as error:
        print('FAIL2. Installation failed.', error, file=sys.stderr)
        sys.exit(2)
    except (OSError, subprocess.SubprocessError) as error:
        print('SKIP3. Skip annotation until installation is available.', error,
              'Check access, permissions and storage. Supply all three archives for offline use.',
              file=sys.stderr)
        sys.exit(3)
