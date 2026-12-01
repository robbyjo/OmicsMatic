"""Create-only GCS mirror with exact-generation full readback; no analysis.

Run on an authorized host with an existing gcloud identity. Credentials never
leave that host. Original files, existing objects and unrelated prefixes are
never overwritten or deleted.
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


def require(value, message):
    if not value: raise ValueError(message)


class Unavailable(Exception):
    pass


TABLE = []
for i in range(256):
    value = i
    for _ in range(8): value = (value >> 1) ^ (0x82F63B78 if value & 1 else 0)
    TABLE.append(value)


def crc_update(crc, raw):
    for byte in raw: crc = TABLE[(crc ^ byte) & 255] ^ (crc >> 8)
    return crc


def fingerprint(stream, maximum=None):
    sha, md5, crc, size = hashlib.sha256(), hashlib.md5(), 0xFFFFFFFF, 0
    while True:
        raw = stream.read(1048576)
        if not raw: break
        size += len(raw)
        require(maximum is None or size <= maximum, 'Complete payload exceeds its declared size')
        sha.update(raw); md5.update(raw); crc = crc_update(crc, raw)
    return dict(bytes=size, sha256=sha.hexdigest(), crc32c=base64.b64encode((crc ^ 0xFFFFFFFF).to_bytes(4, 'big')).decode(), md5Hash=base64.b64encode(md5.digest()).decode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True); parser.add_argument('--lock', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True); args = parser.parse_args()
    source, lockpath, out = args.source.resolve(strict=True), args.lock.resolve(strict=True), args.out.resolve()
    require(not out.exists() and out.parent.is_dir(), 'NEW receipt with existing parent required')
    lock = json.loads(lockpath.read_bytes()); approved = lock['approved_gcs_root']; prefix = lock['gcs_bundle_prefix']
    require(approved.startswith('gs://') and approved.endswith('/') and prefix.startswith(approved) and prefix.endswith('/'), 'Destination escapes approved GCS prefix')
    parsed = urllib.parse.urlsplit(prefix); bucket, stem = parsed.netloc, parsed.path.lstrip('/')
    require(bucket and not parsed.query and not parsed.fragment and '..' not in PurePosixPath(stem).parts, 'Invalid approved GCS destination')
    require((crc_update(0xFFFFFFFF, b'123456789') ^ 0xFFFFFFFF) == 0xE3069283, 'CRC32C implementation self-check failed')
    executable = shutil.which('gcloud')
    if executable is None: raise Unavailable('gcloud missing; use the authorized GCS host')

    def request(url, method='GET', data=None, content_type=None, missing=False):
        result = subprocess.run([executable, 'auth', 'print-access-token'], capture_output=True, text=True, timeout=60)
        if result.returncode != 0 or not result.stdout.strip(): raise Unavailable('Existing GCS credentials unavailable on the authorized host')
        token = result.stdout.strip()
        headers = {'Authorization': 'Bearer ' + token, 'User-Agent': 'OmicsMatic-create-only-frozen-reference-mirror'}
        if content_type: headers['Content-Type'] = content_type
        req = urllib.request.Request(url, headers=headers, data=data, method=method)
        try: return urllib.request.urlopen(req, timeout=180)
        except urllib.error.HTTPError as error:
            if missing and error.code == 404: return None
            if error.code in [400, 401, 403, 404, 408, 429, 500, 502, 503, 504]:
                raise Unavailable('GCS prerequisite/transfer unavailable (HTTP' + str(error.code) + '); require get/create access to the approved prefix and valid host credentials') from error
            raise
        except (urllib.error.URLError, TimeoutError) as error:
            raise Unavailable('GCS transfer unavailable; retain all original inputs and retry with a NEW receipt') from error

    rows = {}
    for name, expected in lock['files'].items():
        relative = PurePosixPath(name)
        require(not relative.is_absolute() and '..' not in relative.parts and str(relative) == name, 'Unsafe reference member')
        path = source / name
        require(path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(source), 'Unsafe or missing reference input')
        with path.open('rb') as stream: raw = stream.read(expected['bytes'] + 1)
        original = fingerprint(io.BytesIO(raw), expected['bytes'])
        require(all(original[k] == expected[k] for k in ['bytes', 'sha256']), 'Original reference bytes differ: ' + name)
        object_name = stem + name
        require(('gs://' + bucket + '/' + object_name).startswith(approved), 'Object escapes approved prefix')
        endpoint = 'https://storage.googleapis.com/storage/v1/b/' + urllib.parse.quote(bucket, safe='') + '/o/' + urllib.parse.quote(object_name, safe='')
        response = request(endpoint, missing=True); created = False
        if response is None:
            query = urllib.parse.urlencode(dict(uploadType='media', name=object_name, ifGenerationMatch='0'))
            upload = 'https://storage.googleapis.com/upload/storage/v1/b/' + urllib.parse.quote(bucket, safe='') + '/o?' + query
            try:
                with request(upload, 'POST', raw, 'application/octet-stream') as response: metadata = json.load(response)
                created = True
            except urllib.error.HTTPError as error:
                if error.code != 412: raise
                with request(endpoint) as response: metadata = json.load(response)
        else:
            with response: metadata = json.load(response)
        generation = metadata['generation']
        require(re.fullmatch('[0-9]+', generation) and metadata['bucket'] == bucket and metadata['name'] == object_name
            and int(metadata['size']) == original['bytes'] and metadata['crc32c'] == original['crc32c'], 'GCS original-object metadata differs')
        with request(endpoint + '?' + urllib.parse.urlencode(dict(alt='media', generation=generation))) as response:
            readback = fingerprint(response, original['bytes'])
        require(readback == original, 'Complete generation-pinned GCS readback differs: ' + name)
        rows[name] = dict(uri='gs://' + bucket + '/' + object_name, generation=generation, **original,
            created_if_generation_match_zero=created, full_generation_readback_verified=True, source_url=expected['source_url'])
        print(json.dumps(dict(member=name, generation=generation, full_readback='PASS')), flush=True)
    receipt = dict(schema_version=1, status='PASS_COMPLETE_CREATE_ONLY_GCS_REFERENCE_MIRROR_AND_EXACT_GENERATION_READBACK',
        recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), approved_gcs_root=approved, bundle_prefix=prefix,
        source_commit=lock['source_commit'], files=rows, complete_input_pairs=lock['complete_input_pairs'], reference_contigs=lock['reference_contigs'],
        reference_bases=lock['reference_bases'], credentials_exported=False, original_inputs_or_existing_objects_overwritten_or_deleted=False,
        scientific_analysis_executed=False, whole_goal_complete=False)
    with out.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(receipt, indent=2) + '\n')
    print('PASS: complete frozen reference bundle stored and independently read back at exact GCS generations', flush=True)


if __name__ == '__main__':
    try: main()
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        print(('SKIP3: dependent reference use remains skipped. ' if code == 3 else 'FAIL2: no complete reference mirror admitted. ')
            + str(error) + '. Retain original inputs and use a NEW receipt after resolving the named permission, prerequisite or integrity failure. Existing GCS objects are never overwritten or deleted.', file=sys.stderr)
        sys.exit(code)
