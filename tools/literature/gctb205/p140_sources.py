"""Verify the P140 scoring script and the directory of its named public LD archive."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen
import zipfile

ARCHIVE = 'https://cnsgenomics.com/data/GCTB/band_ukb_10k_hm3.zip'
ARCHIVE_BYTES = 10161225201
CODE_URL = 'https://zenodo.org/records/15584414/files/Fields_genetics-main-030625.zip?download=1'
CODE_SHA = '5fa4f2fb67842485c911aa96a42c8a97a8efbdd1a469969fce8b9e8a93ae94ae'
COMMIT = '7827a342759add6d4eaa9afb73246c1a0db63640'
SCRIPT = 'lifelines/EducFieldSbayesR.sh'
SCRIPT_SHA = '5adfee23e187786503ad5f4fb65b20ac5bcb27b4dc6491d94d07a320b35df096'
RECIPE = ['--sbayes','R','--ldm','${gctbpath}/band_ukb_10k_hm3/band_chr${c}.ldm.sparse',
          '--pi','0.95,0.02,0.02,0.01','--gamma','0.0,0.01,0.1,1','--gwas-summary','../../TEMP/${trait}.ma',
          '--chain-length','10000','--burn-in','2000','--out-freq','10','--out','../../TEMP/sbayeschr/${trait}_${c}']


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


class RemoteArchive(io.RawIOBase):
    """Use exact HTTP ranges so inspecting a ZIP64 directory does not copy the full ZIP."""
    def __init__(self):
        super().__init__()
        self.position = 0
        with urlopen(Request(ARCHIVE, method='HEAD'), timeout=60) as reply:
            require(int(reply.headers['Content-Length']) == ARCHIVE_BYTES, 'LD archive size changed')
            self.etag = reply.headers['ETag']

    def seek(self, offset, whence=0):
        self.position = [0, self.position, ARCHIVE_BYTES][whence] + offset
        return self.position

    def tell(self):
        return self.position

    def seekable(self):
        return True

    def read(self, size=-1):
        end = ARCHIVE_BYTES if size < 0 else min(self.position + size, ARCHIVE_BYTES)
        if end <= self.position:
            return b''
        byte_range = f'{self.position}-{end-1}'
        with urlopen(Request(ARCHIVE, headers={'Range': 'bytes='+byte_range, 'If-Match': self.etag}), timeout=180) as reply:
            require(reply.status == 206 and reply.headers['Content-Range'] == f'bytes {byte_range}/{ARCHIVE_BYTES}',
                    'Exact LD archive byte range required')
            result = reply.read(end-self.position)
        require(len(result) == end-self.position, 'Incomplete range')
        self.position = end
        return result


def inspect():
    with urlopen(CODE_URL, timeout=60) as reply:
        code = reply.read(53896)
    require(len(code) == 53895 and sha(code) == CODE_SHA, 'Publication code archive differs')
    with zipfile.ZipFile(io.BytesIO(code)) as z:
        script = z.read('Fields_genetics-main-030625/'+SCRIPT)
        names = {Path(n).name for n in z.namelist()}
    with urlopen('https://raw.githubusercontent.com/rosacheesman/Fields_genetics/'+COMMIT+'/'+SCRIPT, timeout=60) as reply:
        require(reply.read(4654) == script and sha(script) == SCRIPT_SHA, 'Archived and pinned GitHub recipes differ')
    lines = script.decode().splitlines()
    require(lines[39].split()[1:] == RECIPE and 'seq 1 22' in lines[37], 'Changed model or chromosome loop')
    missing = ['gwas_to_ma.R','sbayesr_concatenate_weights.R','GWASSumCleanProtocolEducFields.sh']
    require(not (set(missing) & names), 'Previously missing preparation code is now available')
    with RemoteArchive() as remote, zipfile.ZipFile(remote) as z:
        entries = {}
        for c in range(1,23):
            for ext in ('bin','info'):
                path = f'band_ukb_10k_hm3/band_chr{c}.ldm.sparse.{ext}'
                item = z.getinfo(path)
                entries[path] = dict(bytes=item.file_size, compressed_bytes=item.compress_size, zip_crc32=f'{item.CRC:08x}')
        readme = z.read('band_ukb_10k_hm3/README')
    return dict(paper='P140',doi='10.1038/s41588-025-02391-z',code_archive_url=CODE_URL,code_archive_sha256=CODE_SHA,
                github_commit=COMMIT,script=SCRIPT,script_sha256=SCRIPT_SHA,reference_archive=ARCHIVE,
                archive_bytes=ARCHIVE_BYTES,archive_etag=remote.etag,reference_members=entries,readme_sha256=sha(readme),
                chromosome_fits_per_field=22,fields=10,fit_argv_after_executable=RECIPE,explicit_seed=False,explicit_thin=False,
                out_freq_is_sampling_thin=False,missing_from_archived_code=missing,
                downstream='Concatenate weights, then PLINK 1.9 score with a 0-to-1 threshold range. Cohort scoring requires authorized genotypes.',
                author_execution_authenticated=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = inspect()
    with args.out.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
