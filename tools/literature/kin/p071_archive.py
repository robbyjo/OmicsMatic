"""Survey public P071 BAM headers and bounded BGZF prefixes without storing sequences."""
import argparse
from collections import Counter
import concurrent.futures
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import socket
import struct
import tempfile
import time
import urllib.error
import urllib.request
import zlib

BASE = "https://download.cncb.ac.cn/gsa-human/HRA008688"
MANIFEST_SHA = "aeba346bbdefe01baf25ee54f4a036d49143d5517b2b8dc5ab3ca03a77e843a6"
LIMIT = 65536
DECODE_LIMIT = 2000000
SCHEMA = 2
FIELDS = ("reference_sequences", "textual_SQ", "has_read_group", "mapped_records_in_prefix", "unmapped_records_in_prefix")


class RangeError(ValueError):
    pass


def error_category(exc):
    if isinstance(exc, urllib.error.HTTPError):
        return "http_" + str(exc.code)
    if isinstance(exc, urllib.error.URLError):
        exc = exc.reason
    if isinstance(exc, (socket.timeout, TimeoutError)):
        return "timeout"
    if isinstance(exc, RangeError):
        return "invalid_range_response"
    if isinstance(exc, (ValueError, struct.error, zlib.error)):
        return "invalid_or_incomplete_bam_header"
    return "transport_error"


def read_response(response, prefix):
    if not prefix:
        data = response.read(DECODE_LIMIT + 1)
        if len(data) > DECODE_LIMIT:
            raise ValueError("Manifest exceeds supported size")
        return data, {}
    status = response.status
    if status not in (200, 206) or response.headers.get("Content-Encoding", "identity").lower() != "identity":
        raise RangeError("Expected an unencoded BAM response with status 200 or 206")
    content_range = response.headers.get("Content-Range")
    size = response.headers.get("Content-Length")
    if size is not None and not re.fullmatch(r"[0-9]+", size):
        raise RangeError("Invalid Content-Length")
    if status == 206:
        m = re.fullmatch(r"bytes 0-([0-9]+)/(\*|[0-9]+)", content_range or "")
        if not m:
            raise RangeError("The server did not return the requested zero-based prefix")
        length = int(m[1]) + 1
        if length > LIMIT or (m[2] != "*" and length > int(m[2])) or (size is not None and int(size) != length):
            raise RangeError("Content-Range length, total or Content-Length is inconsistent")
    else:
        if content_range is not None:
            raise RangeError("Unexpected Content-Range on a full-body 200 response")
        length = LIMIT if size is None else min(LIMIT, int(size))
    data = response.read(length)
    if not data or ((status == 206 or size is not None) and len(data) != length):
        raise RangeError("Incomplete or empty BAM response")
    return data, dict(http_status=status, content_range=content_range, compressed_prefix_bytes=len(data),
                      compressed_prefix_sha256=hashlib.sha256(data).hexdigest())


def fetch(url, prefix=False, attempts=3, errors=None):
    headers = {"User-Agent":"OmicsMatic/0.4.1 scholarly data access", "Accept-Encoding":"identity"}
    if prefix:
        headers["Range"] = "bytes=0-" + str(LIMIT-1)
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=14) as response:
                return read_response(response, prefix)
        except (OSError, ValueError, EOFError, http.client.HTTPException) as exc:
            if errors is not None:
                errors[error_category(exc)] += 1
            if attempt+1 == attempts:
                raise
            time.sleep(1.5*(attempt+1))


def bam_prefix(data):
    if len(data) > LIMIT:
        raise RangeError("BAM prefix exceeds the compressed byte limit")
    decoded = bytearray()
    offset = 0
    while offset + 12 <= len(data) and len(decoded) < DECODE_LIMIT:
        if data[offset:offset+4] != b"\x1f\x8b\x08\x04":
            raise ValueError("Invalid BGZF member signature")
        extra_end = offset + 12 + struct.unpack_from("<H", data, offset+10)[0]
        if extra_end > len(data):
            break
        at, size = offset+12, None
        while at < extra_end:
            if at+4 > extra_end:
                raise ValueError("Truncated BGZF extra subfield")
            field, n = struct.unpack_from("<2sH", data, at)
            at += 4
            if at+n > extra_end:
                raise ValueError("BGZF subfield exceeds XLEN")
            if field == b"BC":
                if n != 2 or size is not None:
                    raise ValueError("Invalid duplicate or malformed BGZF BC size")
                size = struct.unpack_from("<H", data, at)[0]+1
            at += n
        if size is None or size < extra_end-offset+8:
            raise ValueError("Missing or invalid BGZF member length")
        end = offset+size
        inflater = zlib.decompressobj(31)
        member = inflater.decompress(data[offset:end], LIMIT+1)
        if len(member)>LIMIT or inflater.unused_data or inflater.eof != (end <= len(data)):
            raise ValueError("BGZF compressed or uncompressed size mismatch")
        decoded.extend(member[:DECODE_LIMIT-len(decoded)])
        offset = end
    return decoded


def inspect_bam(data):
    decoded = bam_prefix(data)
    if len(decoded)<12 or decoded[:4]!=b"BAM\x01":
        raise ValueError("Missing BAM binary header")
    length=struct.unpack_from("<i",decoded,4)[0]
    if length<0 or length+12>len(decoded):
        raise ValueError("Header text exceeds the decoded prefix")
    text=bytes(decoded[8:8+length]).decode("utf-8")
    nref=struct.unpack_from("<i",decoded,8+length)[0]
    if nref<0:
        raise ValueError("Invalid reference count")
    pos=12+length
    for _ in range(nref):
        if pos+4>len(decoded):
            raise ValueError("Truncated BAM dictionary entry length")
        n=struct.unpack_from("<i",decoded,pos)[0]
        if n<2 or pos+8+n>len(decoded):
            raise ValueError("Invalid or incomplete BAM dictionary entry")
        name=decoded[pos+4:pos+4+n]
        if name[-1] or 0 in name[:-1] or struct.unpack_from("<i",decoded,pos+4+n)[0]<0:
            raise ValueError("Invalid BAM reference name or length")
        pos+=8+n
    unmapped=mapped=0
    while pos+4<=len(decoded):
        block=struct.unpack_from("<i",decoded,pos)[0]
        if block<32:
            raise ValueError("Invalid BAM core length")
        if pos+4+block>len(decoded):
            break
        name_length=decoded[pos+12]
        cigar_count=struct.unpack_from("<H",decoded,pos+16)[0]
        sequence_length=struct.unpack_from("<i",decoded,pos+20)[0]
        if (name_length < 1 or sequence_length < 0 or 32+name_length+4*cigar_count+(sequence_length+1)//2+sequence_length>block
                or decoded[pos+35+name_length]!=0):
            raise ValueError("BAM variable-length record data exceed their block or lack a terminated name")
        ref=struct.unpack_from("<i",decoded,pos+4)[0]
        if ref < -1 or ref >= nref:
            raise ValueError("BAM record refID outside the reference dictionary")
        flag=struct.unpack_from("<H",decoded,pos+18)[0]
        if flag & 4:
            unmapped+=1
        elif ref<0:
            raise ValueError("Mapped flag with no reference")
        else:
            mapped+=1
        pos+=4+block
    return dict(reference_sequences=nref, textual_SQ=sum(line.startswith("@SQ\t") for line in text.splitlines()),
                has_read_group=any(line.startswith("@RG\t") for line in text.splitlines()),
                mapped_records_in_prefix=mapped, unmapped_records_in_prefix=unmapped)


def read_cache(path, source):
    if not path.is_file():
        return None
    try:
        row=json.loads(path.read_text())
        if any(type(row[k]) is not int or row[k]<0 for k in FIELDS if k!="has_read_group") or type(row["has_read_group"]) is not bool:
            return None
        if set(row)==set(FIELDS) and row["reference_sequences"]==row["mapped_records_in_prefix"]==0:
            return "legacy_zero_dictionary", row
        if row.get("schema_version")==SCHEMA and row.get("source")==source and row.get("parser_sha256")==PARSER_SHA:
            return "current", row
    except (ValueError, KeyError, TypeError):
        return None
    return None


def atomic_json(path, row):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False, encoding="utf-8") as stream:
        tmp=Path(stream.name)
        try:
            json.dump(row, stream)
        except BaseException:
            stream.close()
            tmp.unlink()
            raise
    try:
        os.replace(tmp,path)
    finally:
        tmp.unlink(missing_ok=True)


PARSER_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest",type=Path)
    parser.add_argument("--scratch",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--attempts-per-pass",type=int,default=396)
    args=parser.parse_args()
    if args.workers<1 or args.attempts_per_pass<1:
        parser.error("workers and attempts-per-pass must be positive")
    manifest=args.manifest.read_bytes() if args.manifest else fetch(BASE+"/md5sum.txt",attempts=4)[0]
    if hashlib.sha256(manifest).hexdigest()!=MANIFEST_SHA:
        raise ValueError("Public archive manifest changed")
    all_files={}
    for line in manifest.decode().splitlines():
        md5,path=line.split()
        m=re.fullmatch(r"/HRA008688/(HRR\d+)/\1\.bam",path)
        if not m or not re.fullmatch(r"[0-9a-fA-F]{32}",md5) or m[1] in all_files:
            raise ValueError("Unexpected or duplicate archive row")
        all_files[m[1]]=dict(run=m[1],url=BASE+path.removeprefix("/HRA008688"),manifest_md5=md5.lower(),manifest_sha256=MANIFEST_SHA)
    args.scratch.mkdir(exist_ok=True,parents=True)
    def cached(run):
        return read_cache(args.scratch/(run+".json"),all_files[run])
    def task(run):
        source=all_files[run]
        errors=Counter()
        try:
            data,retrieval=fetch(source["url"],True,errors=errors)
            parsed=inspect_bam(data)
        except (OSError,ValueError,EOFError,zlib.error,http.client.HTTPException) as exc:
            return False,error_category(exc),errors
        row=dict(**parsed,schema_version=SCHEMA,parser_sha256=PARSER_SHA,source=source,retrieval=retrieval)
        atomic_json(args.scratch/(run+".json"),row)
        return True,None,errors
    todo=[run for run in all_files if cached(run) is None]
    n=min(len(todo),args.attempts_per_pass)
    batch=todo if n==len(todo) else [todo[(i*(len(todo)-1))//max(1,n-1)] for i in range(n)]
    failures, transient = Counter(), Counter()
    successes=0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as workers:
        for i,(ok,reason,attempts) in enumerate(workers.map(task,batch),1):
            successes+=ok
            transient.update(attempts)
            if not ok:
                failures[reason]+=1
            if i%20==0:
                print(f"Checked {i} of {len(batch)} requested archive entries",flush=True)
    cached_rows=[row for run in all_files if (row:=cached(run)) is not None]
    rows=[row for _,row in cached_rows]
    legacy=sum(kind=="legacy_zero_dictionary" for kind,_ in cached_rows)
    nr=sum(r["reference_sequences"]>0 for r in rows)
    report=dict(status="COMPLETE" if len(rows)==len(all_files) else "PARTIAL",bioproject="PRJCA028402",accession="HRA008688",
                access_class="Open access",catalog="https://ngdc.cncb.ac.cn/gsa-human/browse/HRA008688",
                manifest_source=BASE+"/md5sum.txt",manifest_sha256=MANIFEST_SHA,manifest_bytes=len(manifest),parser_sha256=PARSER_SHA,
                bams_listed=len(all_files),headers_checked=len(rows),headers_outstanding=len(all_files)-len(rows),
                current_parser_headers=len(rows)-legacy,legacy_zero_dictionary_headers=legacy,
                headers_with_reference_dictionary=nr,headers_without_reference_dictionary=len(rows)-nr,
                headers_with_read_group=sum(r["has_read_group"] for r in rows),
                mapped_records_in_sampled_prefixes=sum(r["mapped_records_in_prefix"] for r in rows),
                unmapped_records_in_sampled_prefixes=sum(r["unmapped_records_in_prefix"] for r in rows),
                last_pass=dict(attempted=len(batch),succeeded=successes,failed=len(batch)-successes,
                               failed_entries_by_reason=dict(failures),unsuccessful_http_attempts_by_reason=dict(transient)),
                measurement="At most 65,536 compressed bytes and 2,000,000 decoded bytes per entry. Complete BAM record blocks within the available prefix are counted. The last BGZF member can be partial; its trailer is verified only when present in full.",
                scope="A BAM with no binary reference dictionary supplies no usable genomic coordinates for KINgaroo. Prior zero-reference results are identified separately; prior positive or incompatible cached entries require a fresh check. This survey does not establish individual identities or reproduce the study HMM.")
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report),flush=True)


if __name__=="__main__":
    main()
