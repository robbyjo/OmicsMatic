# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare two public human assembly excerpts for the P247 ART check."""
import argparse
import gzip
import hashlib
import io
from pathlib import Path
import urllib.request

INDEX = ('https://raw.githubusercontent.com/human-pangenomics/HPP_Year1_Assemblies/'
         '12656b82a42cd4ec6d421abe7fd4ebdeca74b41c/assembly_index/Year1_assemblies_v2_genbank.index')
ROOT = ('https://human-pangenomics.s3.us-west-2.amazonaws.com/working/HPRC/HG00438/'
        'assemblies/year1_f1_assembly_v2_genbank/')
PARTS = (
    ('paternal', 'HG00438#1#JAHBCB010000001.1',
     '21155af716e52aeff1339dcf8695ee5dcc1befbd054901c22dcd4f3dd57a9c28',
     'ddaaea7acdef8fc1ecbc266f87d6f170e493d5a01723f2f06c4c2e54886e87b7'),
    ('maternal', 'HG00438#2#JAHBCA010000001.1',
     'a66a0596f0267b83cb73555aaa3b89fb71c278b4fcb03f20f002d78224b7b871',
     '8bdfd136f1e3d60d5467971ffa137fcae5d33bd04a0246ea2dac40ddfcba8c1d'),
)


def checked(data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError('Unexpected public input digest. Verify the HPRC release.')
    return data


def prepare(out):
    with urllib.request.urlopen(INDEX, timeout=60) as source:
        index = checked(source.read(1000000), '591e2cbfc85fd7bcb577c6bc9975251031932fbd56062d274511fb2a51695bd8')
    inputs = {}
    for hap, (parent, contig, block_hash, seq_hash) in enumerate(PARTS, 1):
        name = 'HG00438.' + parent + '.f1_assembly_v2_genbank.fa.gz'
        if name.encode() not in index:
            raise ValueError('Check assembly index for ' + name)
        req = urllib.request.Request(ROOT + name, headers={'Range': 'bytes=0-16383'})
        with urllib.request.urlopen(req, timeout=60) as source:
            if source.status != 206 or not source.headers.get('Content-Range', '').startswith('bytes 0-16383/'):
                raise ValueError('The server must support byte ranges.')
            block = checked(source.read(16385), block_hash)
        with gzip.GzipFile(fileobj=io.BytesIO(block)) as stream:
            lines = stream.read(20000).splitlines()
        if lines[0].split()[0] != ('>' + contig).encode():
            raise ValueError('Unexpected HPRC contig.')
        seq = checked(b''.join(lines[1:])[:12000].upper(), seq_hash)
        inputs['HG00438.' + str(hap) + '.fa'] = b'>' + contig.encode() + b'\n' + b''.join(
            seq[i:i+60] + b'\n' for i in range(0, len(seq), 60))
    out.mkdir(mode=0o700)
    for name, data in inputs.items():
        with (out / name).open('xb') as dest:
            dest.write(data)
        print(hashlib.sha256(data).hexdigest(), name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    prepare(parser.parse_args().out)
