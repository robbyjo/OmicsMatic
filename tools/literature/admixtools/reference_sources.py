"""Generate a source/version/terms lock for exact unmodified reference archives."""
import argparse
import hashlib
import json
from pathlib import Path

PREFIX = 'gs://fhs-data/joehanes/omicsmatic/references/admixtools/original-v1/'
HARVARD = 'https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/'
GITHUB = 'https://codeload.github.com/DReichLab/AdmixTools/tar.gz/'
SOURCE = {
    'v5.1.tar.gz': (GITHUB + '0f626321ba6bfede857dad3d33d58687be72274f', '8545489d9773c91f2a368d02e30ebf9e15d15bfa3776d894b6e96b5b01ac2624'),
    'v7.0.1.tar.gz': (GITHUB + '3ec6835661c795cda9f118616321852fe0e47c6e', 'faeb1d28fa4a1b92e3a6e2f5a7cd366a6ca000f21f4f28f3a339a3200134af70'),
    'p071-original.tar.gz': (GITHUB + 'b4ca5993916c914a8f3ee6821cd7eb2354de45c0', '5cf53af142fe8a4cbc3373bb7872cbd1fa9b80e8707fae9ea3eca4604c72ffee'),
    'examples.tar.gz': (HARVARD + 'AdmixTools_Example_Data.tar_.gz', '61db38489a59a683ada6de439525949b5d8b455cdec4830b7f6094bde925913b'),
}
UBUNTU = {
    'libgsl-dev_2.7.1+dfsg-6ubuntu2_amd64.deb':'a93350a23826d58dff49bcd6fdcbcd669c9571ff5d9b3f10ac0bdb337503d581',
    'libgsl27_2.7.1+dfsg-6ubuntu2_amd64.deb':'a633774cf0eb1e5cd9fa7671da18ce503ef4d31585d52e27c56de7effcdb321e',
    'libgslcblas0_2.7.1+dfsg-6ubuntu2_amd64.deb':'34ba0c31dd59224734a8cfba704ac381a11bcdb2ba91ff09888e8eda173617d4',
    'libopenblas-pthread-dev_0.3.26+ds-1ubuntu0.1_amd64.deb':'01ae4d0433927e4109ae614c047f9df55dc3c8515e6369423f36f5e18d59101e',
    'libopenblas0-pthread_0.3.26+ds-1ubuntu0.1_amd64.deb':'7dc3b4384c02aecb87eb8b70fa26c5843a08af242f4638aa4b36922bdc4f5b04',
}
for name, digest in UBUNTU.items():
    folder = 'o/openblas/' if 'openblas' in name else 'g/gsl/'
    SOURCE[name] = ('https://archive.ubuntu.com/ubuntu/pool/universe/' + folder + name, digest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    files = {}
    for name, (url, digest) in SOURCE.items():
        path = args.source / name
        with path.open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != digest:
                raise ValueError('Incorrect reference bytes for ' + name)
        files[name] = dict(source_url=url, sha256=digest, bytes=path.stat().st_size)
    metadata = {
        'software_terms': 'Original 2010 Harvard University and Broad Institute notice in each archive README permits copying for noncommercial purposes with the notice retained.',
        'libraries': 'Unmodified Ubuntu Noble distribution packages. Component copyright and license files are included in each archive.',
        'example_data': 'Complete unmodified example archive linked by the authors for running their demonstrations. Original source access via Reich Laboratory. Restrict its use to the authorized academic reference scope; no individually derived study results are included.',
        'primary_paper': {'doi':'10.1534/genetics.112.145037',
                          'source_url':HARVARD + '2012_Patterson_AncientAdmixture_Genetics.pdf',
                          'bytes':1923995, 'sha256':'5f45c338c596fd9e6c0c621e9e673672e756d9a5885405d6682d1f1d2e48e8e9',
                          'availability':'Restore directly from the original author-hosted PDF; retained privately on the authorized host.'},
    }
    with args.out.open('x') as out:
        json.dump(dict(gcs_bundle_prefix=PREFIX,files=files,metadata=metadata),out,indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
