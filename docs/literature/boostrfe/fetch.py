"""Optionally stage five public Zenodo members for verify.py, without fetching 7.7 GB."""
from argparse import ArgumentParser
from pathlib import Path
from urllib.request import Request, urlopen
import zlib

URL = 'https://zenodo.org/api/records/17174974/files/m_ota_causal_geneRegulation_paper_v3.zip/content'
SIZE = 7730808463
# Member path, local header offset, compressed bytes, plain bytes and CRC32 from the v3 central directory.
MEMBERS = [
    ('data/LoF/raw_burden/Backman_2021_86_M1_001.summary_statistics.csv',5312570061,273547,887960,83511723),
    ('data/LoF/GeneBayes_geneFeatures/s_het.tsv',5353653072,520825,1608729,1209273249),
    ('data/LoF/GeneBayes_geneFeatures/celltype_nTPM.tsv',5354173996,2071034,6358325,1392150118),
    ('code/data_preparation/GeneBayes/prepare_features.py',7730572235,1706,4485,4141441674),
    ('code/data_preparation/GeneBayes/prepare_features_signed.py',7730574366,1662,4396,1888729168),
]


def extract(name, offset, compressed, size, crc):
    end = offset + compressed + 2047
    bounds = f'{offset}-{end}'
    request = Request(URL, headers={'Range':'bytes='+bounds, 'User-Agent':'OmicsMatic-source-check'})
    with urlopen(request,timeout=90) as response:
        if response.status != 206 or response.headers.get('Content-Range') != f'bytes {bounds}/{SIZE}':
            raise ValueError('Unexpected ZIP range. Extract manually from P023 v3.')
        buf = response.read(compressed+2048)
    length = int.from_bytes(buf[26:28],'little')
    start = 30 + length + int.from_bytes(buf[28:30],'little')
    if buf[:4] != b'PK\x03\x04' or buf[30:30+length] != name.encode():
        raise ValueError('Unexpected member header for '+name)
    engine = zlib.decompressobj(-15)
    raw = engine.decompress(buf[start:start+compressed],size+1)
    if not engine.eof or len(raw)!=size or zlib.crc32(raw)!=crc:
        raise ValueError('Invalid member data for '+name)
    return raw


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    args = parser.parse_args()
    args.source.mkdir(parents=True,exist_ok=False)
    for item in MEMBERS:
        data = extract(*item)
        name = Path(item[0]).name
        with (args.source/name).open('xb') as stream:
            stream.write(data)
        print(name, len(data))
    print('Run verify.py to check all five SHA-256 hashes before use.')
