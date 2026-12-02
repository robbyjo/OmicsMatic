"""Mirror a complete locked reference bundle create-only; verify full exact generations.

Run on an authorized host with its own gcloud credentials. The explicit approved
prefix must contain the locked destination. Existing objects are never replaced.
"""
import argparse
import base64
import datetime
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request


class Unavailable(Exception):
    pass


def require(value, message):
    if not value: raise ValueError(message)


TABLE = []
for i in range(256):
    value = i
    for _ in range(8): value = (value >> 1) ^ (0x82F63B78 if value & 1 else 0)
    TABLE.append(value)


def fingerprint(stream, maximum):
    sha, md5, crc, size = hashlib.sha256(), hashlib.md5(), 0xFFFFFFFF, 0
    while True:
        raw = stream.read(1048576)
        if not raw: break
        size += len(raw); require(size <= maximum, 'Object exceeds complete declared size')
        sha.update(raw); md5.update(raw)
        for byte in raw: crc = TABLE[(crc ^ byte) & 255] ^ (crc >> 8)
    return dict(bytes=size, sha256=sha.hexdigest(), md5Hash=base64.b64encode(md5.digest()).decode(),
        crc32c=base64.b64encode((crc ^ 0xFFFFFFFF).to_bytes(4, 'big')).decode())


def mirror(source, lockpath, out, approved, maximum):
    source, lockpath, out = source.resolve(strict=True), lockpath.resolve(strict=True), out.resolve()
    require(source.is_dir() and not out.exists() and out.parent.is_dir(), 'Existing source and NEW receipt required')
    lock = json.loads(lockpath.read_bytes()); prefix = lock['gcs_bundle_prefix']
    require(approved.startswith('gs://') and approved.endswith('/') and prefix.startswith(approved) and prefix.endswith('/'), 'Destination escapes explicit approved prefix')
    parsed = urllib.parse.urlsplit(prefix); bucket, stem = parsed.netloc, parsed.path.lstrip('/')
    require(bucket and not parsed.query and not parsed.fragment and '..' not in PurePosixPath(stem).parts, 'Invalid GCS destination')
    require(fingerprint(io.BytesIO(b'123456789'), 9)['crc32c'] == '4waSgw==', 'CRC32C self-check failed')
    executable = shutil.which('gcloud')
    if executable is None: raise Unavailable('gcloud missing on authorized host')

    def request(url, method='GET', data=None, missing=False):
        auth = subprocess.run([executable, 'auth', 'print-access-token'], capture_output=True, text=True, timeout=60)
        if auth.returncode or not auth.stdout.strip(): raise Unavailable('Existing permitted gcloud identity unavailable')
        req = urllib.request.Request(url, method=method, data=data, headers={'Authorization': 'Bearer ' + auth.stdout.strip(),
            'User-Agent': 'OmicsMatic-create-only-complete-reference-mirror', 'Content-Type': 'application/octet-stream'})
        try: return urllib.request.urlopen(req, timeout=300)
        except urllib.error.HTTPError as error:
            if missing and error.code == 404: return None
            if error.code in [401, 403, 404, 408, 429, 500, 502, 503, 504]:
                raise Unavailable('GCS access/transfer unavailable (HTTP' + str(error.code) + '); require get/create access to the explicit approved prefix') from error
            raise
        except (urllib.error.URLError, TimeoutError) as error:
            raise Unavailable('GCS transfer unavailable; retain source files and use a NEW receipt') from error

    require(isinstance(lock['files'], dict) and lock['files'], 'Complete nonempty reference lock required')
    rows = {}
    for name, expected in lock['files'].items():
        member = PurePosixPath(name)
        require(not member.is_absolute() and '..' not in member.parts and str(member) == name and '\\' not in name, 'Unsafe reference member')
        path = source / name; require(path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(source), 'Missing/linked/escaping reference file')
        require(isinstance(expected['bytes'], int) and 0 <= expected['bytes'] <= maximum, 'Invalid complete object length or capacity')
        with path.open('rb') as stream: raw = stream.read(expected['bytes'] + 1)
        original = fingerprint(io.BytesIO(raw), expected['bytes'])
        require(all(original[k] == expected[k] for k in ['bytes', 'sha256']), 'Source reference identity differs: ' + name)
        if 'md5' in expected: require(base64.b64decode(original['md5Hash']).hex() == expected['md5'], 'Official reference MD5 differs')
        object_name = stem + name
        endpoint = 'https://storage.googleapis.com/storage/v1/b/' + urllib.parse.quote(bucket, safe='') + '/o/' + urllib.parse.quote(object_name, safe='')
        response = request(endpoint, missing=True); created = False
        if response is None:
            query = urllib.parse.urlencode(dict(uploadType='media', name=object_name, ifGenerationMatch='0'))
            upload = 'https://storage.googleapis.com/upload/storage/v1/b/' + urllib.parse.quote(bucket, safe='') + '/o?' + query
            try:
                with request(upload, 'POST', raw) as response: metadata = json.load(response)
                created = True
            except urllib.error.HTTPError as error:
                if error.code != 412: raise
                with request(endpoint) as response: metadata = json.load(response)
        else:
            with response: metadata = json.load(response)
        generation = metadata['generation']
        require(re.fullmatch('[0-9]+', generation) and metadata['bucket'] == bucket and metadata['name'] == object_name
            and int(metadata['size']) == original['bytes'] and metadata['crc32c'] == original['crc32c']
            and metadata['md5Hash'] == original['md5Hash'], 'GCS object metadata differs')
        with request(endpoint + '?' + urllib.parse.urlencode(dict(alt='media', generation=generation))) as response:
            readback = fingerprint(response, original['bytes'])
        require(readback == original, 'Full generation-pinned readback differs: ' + name)
        rows[name] = dict(uri='gs://' + bucket + '/' + object_name, generation=generation, **original,
            created_if_generation_match_zero=created, full_generation_readback_verified=True, source_url=expected['source_url'])
        print(json.dumps(dict(member=name, generation=generation, complete_readback='PASS')), flush=True)
    result = dict(schema_version=1, status='PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK',
        recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), explicit_approved_prefix=approved,
        bundle_prefix=prefix, files=rows, metadata=lock.get('metadata', {}), credentials_exported=False,
        existing_objects_overwritten_or_deleted=False, scientific_analysis_executed=False, whole_goal_complete=False)
    with out.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['source', 'lock', 'out']: parser.add_argument('--' + key, type=Path, required=True)
    parser.add_argument('--approved-prefix', required=True); parser.add_argument('--maximum-object-bytes', type=int, default=1073741824)
    args = parser.parse_args()
    try: mirror(args.source, args.lock, args.out, args.approved_prefix, args.maximum_object_bytes)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        print(('SKIP3: dependent reference use stays skipped. ' if code == 3 else 'FAIL2: no complete reference bundle admitted. ')
            + str(error) + '. Retain original files, resolve the named prerequisite/transfer/integrity/capacity cause and use a NEW receipt. Existing GCS objects are never overwritten or deleted.', file=sys.stderr)
        sys.exit(code)
