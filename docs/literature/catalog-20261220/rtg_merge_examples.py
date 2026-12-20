#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare public GIAB HG002 HiFi control VCFs for a single-sample RTG merge check.

Use --source DIR for offline operation. Supply the first 524288 bytes of each
compressed source as small.bgzf.part and sv.bgzf.part. No other ranges are read.
The control uses DeepVariant, pbsv and HiPhase. P247 used different releases,
Sniffles and WhatsHap. No original P247 call set is reconstructed here.
"""
import argparse
from dataclasses import dataclass
import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import sys
import urllib.request
import zlib


ROOT = ('https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/'
        'PacBio_HiFi-Revio_20231031/pacbio-wgs-wdl_germline_20231031/')
LENGTH = 524288
END = 1000000


@dataclass(frozen=True)
class Control:
    stem: str
    caller: str
    version: str
    source_bytes: int
    range_sha256: str
    output_sha256: str

    @property
    def url(self):
        return ROOT + f'HG002.GRCh38.{self.caller}.phased.vcf.gz'


CONTROLS = (
    Control('small', 'deepvariant', '1.5.0', 160495315,
            '0746e147a37eb66857ed93cf488b780d712b492b281710be90964d8c7ba2649c',
            'ae732d337e735577dd784459b848fa7e656effeaed6c29d364493b12ec377546'),
    Control('sv', 'pbsv', '2.9.0', 4615347,
            '77f77a87b6ba3255acbdeea6a8b925bd15fa11eee749b30190d33bf935661a13',
            '7aa067513c405d4fe65c80f4340725994e3a86f0545db226d980085a82533c1b'),
)


class Unavailable(Exception):
    """The required range cannot be accessed."""


def read_range(control, source):
    name = control.stem + '.bgzf.part'
    try:
        if source is not None:
            path = source / name
            if not path.is_file():
                raise Unavailable(f'Supply the readable file {path}.')
            with path.open('rb') as handle:
                data = handle.read(LENGTH + 1)
        else:
            request = urllib.request.Request(control.url, headers={
                'Range': f'bytes=0-{LENGTH - 1}', 'Accept-Encoding': 'identity',
                'User-Agent': 'OmicsMatic-GIAB-VCF-control',
            })
            with urllib.request.urlopen(request, timeout=60) as response:
                if response.status != 206:
                    raise Unavailable(f'The server did not return a byte range for {name}.')
                expected = f'bytes 0-{LENGTH - 1}/{control.source_bytes}'
                if response.headers.get('Content-Range') != expected:
                    raise ValueError(f'Unexpected Content-Range for {name}. Check the GIAB release.')
                data = response.read(LENGTH)
    except (OSError, HTTPException) as error:
        raise Unavailable(f'Could not read {name}. {error}') from error
    if len(data) != LENGTH or hashlib.sha256(data).hexdigest() != control.range_sha256:
        raise ValueError(f'Wrong size or SHA-256 for {name}. Check bytes 0-{LENGTH - 1} of {control.url}.')
    return data


def complete_blocks(data):
    # A fixed range normally ends inside a member. Never use its partial payload.
    offset = 0
    blocks = []
    while offset + 18 <= len(data):
        header = data[offset:offset + 18]
        if header[:4] != b'\x1f\x8b\x08\x04' or header[10:16] != b'\x06\x00BC\x02\x00':
            raise ValueError(f'Unexpected GIAB BGZF header at byte {offset}.')
        size = 1 + int.from_bytes(header[16:18], 'little')
        if size < 28:
            raise ValueError(f'Invalid BGZF size at byte {offset}.')
        if offset + size > len(data):
            break
        # Gzip mode validates the trailer CRC and uncompressed length at EOF.
        decoder = zlib.decompressobj(31)
        block = decoder.decompress(data[offset:offset + size], 65537)
        if not (decoder.eof and 0 < len(block) <= 65536) or decoder.unused_data or decoder.unconsumed_tail:
            raise ValueError(f'Invalid or incomplete BGZF member at byte {offset}.')
        blocks.append(block)
        offset += size
    return b''.join(blocks), len(blocks), offset


def excerpt(control, data):
    plain, blocks, size = complete_blocks(data)
    kept = []
    positions = set()
    rows = phased = multiallelic = 0
    previous = 0
    for line in plain.splitlines(keepends=True):
        if not line.endswith(b'\n'):
            raise ValueError('Incomplete line before interval boundary.')
        if not line.startswith(b'#'):
            fields = line.rstrip(b'\r\n').split(b'\t')
            if len(fields) != 10 or fields[0] != b'chr1':
                raise ValueError('Expected a single-sample chr1 record.')
            pos = int(fields[1])
            if pos < 1 or pos < previous:
                raise ValueError('Invalid or unsorted chr1 positions.')
            if pos > END:
                break
            previous = pos
            positions.add(pos)
            rows += 1
            phased += b'|' in fields[9].split(b':', 1)[0]
            multiallelic += b',' in fields[4]
        kept.append(line)
    else:
        raise ValueError('The verified prefix does not span the entire interval.')
    vcf = b''.join(kept)
    checksum = hashlib.sha256(vcf).hexdigest()
    if checksum != control.output_sha256:
        raise ValueError(f'Unexpected {control.caller} excerpt. Check input release and record boundaries.')
    info = dict(source_url=control.url, source_bytes=control.source_bytes, caller=control.caller,
                version=control.version, phasing='HiPhase 0.10.2', range_start=0, range_end=LENGTH - 1,
                range_bytes=LENGTH, range_sha256=control.range_sha256,
                complete_bgzf_blocks=blocks, complete_bgzf_bytes=size,
                sha256=checksum, bytes=len(vcf), rows=rows, phased=phased, multiallelic=multiallelic)
    return vcf, info, positions


def prepare(out, source):
    if out.exists() or out.is_symlink():
        raise FileExistsError(f'Use a new --out directory. {out} already exists.')
    contents = {}
    files = {}
    starts = []
    for control in CONTROLS:
        name = control.stem + '.vcf'
        contents[name], files[name], positions = excerpt(control, read_range(control, source))
        starts.append(positions)
    report = dict(sample='HG002', reference='GRCh38', interval=f'chr1:1-{END}',
                  selection='One-based POS inclusive. Original headers and records, all filters.',
                  scope='External GIAB HiFi control only. P247 Sniffles and WhatsHap inputs remain unverified.',
                  shared_positions=len(starts[0] & starts[1]), files=files)
    contents['sources.json'] = (json.dumps(report, indent=2) + '\n').encode()
    # Validate both ranges before creating the directory. Write the receipt last.
    out.mkdir(mode=0o700)
    created = []
    try:
        for name, data in contents.items():
            path = out / name
            with path.open('xb') as handle:
                created.append(path)
                handle.write(data)
    except OSError:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        out.rmdir()
        raise
    print(f'Prepared {out}. Read sources.json. {report["scope"]}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True, help='new private output directory')
    parser.add_argument('--source', type=Path, help='offline directory with small.bgzf.part and sv.bgzf.part')
    args = parser.parse_args()
    try:
        prepare(args.out, args.source)
    except Unavailable as error:
        print(f'SKIP3. EXAMPLES SKIPPED. {error} Supply both pinned ranges with --source DIR '
              'if permitted. Otherwise skip the public comparison.', file=sys.stderr)
        return 3
    except (ValueError, OSError, zlib.error) as error:
        print(f'FAIL2. EXAMPLES FAILED. {error} Check the inputs and output permissions. '
              'Discard incomplete outputs and use a new --out path.', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
