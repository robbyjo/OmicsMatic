"""Inventory the deposited program and read-group headers of the public P056 mouse capture project."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import ftplib
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time
from urllib.parse import quote, unquote, urlencode
import zlib

import requests


FIELDS = ("run_accession", "experiment_accession", "sample_accession", "sample_alias", "tax_id",
          "scientific_name", "library_strategy", "library_selection", "library_layout", "instrument_model",
          "first_public", "submitted_ftp", "submitted_md5", "submitted_bytes", "submitted_format")
PROJECT = "PRJEB26559"
METADATA = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urlencode(
    {"accession": PROJECT, "result": "read_run", "fields": ",".join(FIELDS), "format": "json", "limit": 0})


def sha(data):
    return hashlib.sha256(data).hexdigest()


def put(path, data):
    temp = path.with_suffix(path.suffix + ".part")
    temp.write_bytes(data)
    temp.replace(path)


def encode(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode()


def get_metadata(folder):
    path = folder / "ena-runs.json"
    if not path.exists():
        response = requests.get(METADATA, timeout=(12, 80))
        response.raise_for_status()
        result = response.json()
        if not isinstance(result, list) or not result:
            raise ValueError("ENA returned an empty run report")
        put(path, encode(sorted(result, key=lambda x: x["run_accession"])))
    rows = json.loads(path.read_bytes())
    ids = [row["run_accession"] for row in rows]
    if len(set(ids)) != len(ids) or not all(re.fullmatch(r"ERR[0-9]+", x) for x in ids):
        raise ValueError("Invalid or repeated run in ENA report")
    if any(row["tax_id"] != "10090" for row in rows):
        raise ValueError("Review unexpected taxonomy before including additional runs")
    return rows


def vint(data, offset, maximum):
    """Return the unsigned value and end offset of an ITF8 or LTF8 field."""
    first = data[offset]
    width = 1
    mask = 128
    while width < maximum and first & mask:
        width += 1
        mask >>= 1
    if maximum == 5 and width == 5:
        value = ((first & 15) << 28) | (int.from_bytes(data[offset+1:offset+4], "big") << 4) | (data[offset+4] & 15)
    else:
        prefix = 0 if width == 9 else first & ((1 << (8 - width)) - 1)
        value = (prefix << (8 * (width-1))) | int.from_bytes(data[offset+1:offset+width], "big")
    return value, offset + width


def first_container(data):
    if len(data) < 64 or data[:6] != b"CRAM\x03\x00":
        raise ValueError("Expected a CRAM 3.0 file definition")
    length = int.from_bytes(data[26:30], "little")
    pos = 30
    for size in (5, 5, 5, 5, 9, 9, 5):
        _, pos = vint(data, pos, size)
    landmarks, pos = vint(data, pos, 5)
    if landmarks > 10000:
        raise ValueError("Invalid CRAM header landmark count")
    for _ in range(landmarks):
        _, pos = vint(data, pos, 5)
    if zlib.crc32(data[26:pos]) != int.from_bytes(data[pos:pos+4], "little"):
        raise ValueError("Invalid CRAM header container checksum")
    return pos + 4 + length


def source(row):
    entries = [row[k].split(";") for k in ("submitted_ftp","submitted_format","submitted_bytes","submitted_md5")]
    if len({len(a) for a in entries}) != 1:
        raise ValueError("ENA file-list cardinalities differ")
    hits = [(u, int(size), md5) for u,fmt,size,md5 in zip(*entries) if fmt=="CRAM"]
    if len(hits) != 1 or not hits[0][0].startswith("ftp.sra.ebi.ac.uk/vol1/run/"):
        raise ValueError("Expected one original CRAM on the public ENA run server")
    u,size,md5 = hits[0]
    return quote(u, safe="/"),size,md5

def get_range(url, amount, total):
    with requests.get(url, headers={"Range":f"bytes=0-{amount-1}", "Accept-Encoding":"identity"},
                      stream=True, timeout=(6, 25)) as response:
        response.raise_for_status()
        limit = min(amount, total)
        if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes 0-{limit-1}/{total}":
            raise ValueError("Archive server did not honor the bounded byte range")
        data = response.raw.read(limit + 1)
        if len(data) != limit:
            raise ValueError("Incomplete range response")
        return data


def fetch_header(url, total):
    errors = []
    for attempt in range(3):
        for scheme in ("https", "http"):
            try:
                full = scheme + "://" + url
                data = get_range(full, 32768, total)
                end = first_container(data)
                if not 50 <= end <= 4194304 or end > total:
                    raise ValueError("Unexpected first CRAM container size")
                if end > len(data):
                    data = get_range(full, end, total)
                    if first_container(data) != end:
                        raise ValueError("CRAM header changed between reads")
                return data[:end], scheme
            except (requests.RequestException, OSError, ValueError) as exc:
                errors.append(str(exc)[:190])
        time.sleep(attempt + 1)
    host, path = url.split("/", 1)
    ftp = ftplib.FTP(host, timeout=25)
    try:
        ftp.login()
        ftp.voidcmd("TYPE I")
        name = "/" + unquote(path)
        if ftp.size(name) != total:
            raise ValueError("FTP and ENA metadata disagree on the CRAM byte count")
        with ftp.transfercmd("RETR " + name) as conn, conn.makefile("rb") as stream:
            start = stream.read(32768)
            end = first_container(start)
            if not 50 <= end <= min(total,4194304):
                raise ValueError("Invalid first container in FTP source")
            data = start[:end] + stream.read(max(0,end-len(start)))
            if len(data) != end:
                raise ValueError("Incomplete FTP CRAM header")
            return data, "ftp"
    except ftplib.all_errors as exc:
        raise RuntimeError("; ".join(errors[-2:]) + "; " + str(exc)) from exc
    finally:
        ftp.close()


def fields(line):
    return dict(word.split(":",1) for word in line.split("\t")[1:])


def inspect(row, folder):
    run = row["run_accession"]
    info = folder / "records" / (run + ".json")
    raw = folder / "headers" / (run + ".cram-header")
    sam = folder / "headers" / (run + ".sam")
    url,size,md5 = source(row)
    if info.exists():
        saved = json.loads(info.read_bytes())
        if saved["source_cram_md5_ena"] != md5 or saved["cram_header_sha256"] != sha(raw.read_bytes()) or saved["sam_header_sha256"] != sha(sam.read_bytes()):
            raise ValueError("Saved header or source identifier changed for " + run)
        return saved
    header, scheme = fetch_header(url, size)
    parsed = subprocess.run(["samtools","view","-H","--no-PG","-"], input=header, capture_output=True, check=True).stdout
    lines = parsed.decode().splitlines()
    programs = [fields(line) for line in lines if line.startswith("@PG\t")]
    groups = [fields(line) for line in lines if line.startswith("@RG\t")]
    sequences = [fields(line) for line in lines if line.startswith("@SQ\t")]
    if not programs or not groups or not sequences:
        raise ValueError("Incomplete source SAM header for " + run)
    identified = []
    for pg in programs:
        name = pg.get("PN", pg["ID"])
        cmd = pg.get("CL", "")
        if "/biobambam2/" in cmd or name.startswith(("bamadapter","bamreset","bam12auxmerge","bamsormadup","bamstreamingmarkduplicates","bamcollate2","bammarkduplicates")):
            identified.append({"program":name,"version":pg.get("VN"),"id":pg["ID"],"parent":pg.get("PP")})
    rec = {"run":run,"sample":row["sample_accession"],"sample_alias":row["sample_alias"],
           "public":row["first_public"],"source_cram_uri":"https://"+url,"source_cram_bytes":size,
           "source_cram_md5_ena":md5,"retrieved_protocol":scheme,"cram_header_bytes":len(header),
           "cram_header_sha256":sha(header),"sam_header_sha256":sha(parsed),
           "dictionary_sha256":sha(encode([(s["SN"],s["LN"],s.get("M5")) for s in sequences])),
           "sequences":len(sequences),"read_groups":len(groups),"programs":len(programs),"biobambam2":identified}
    put(raw,header)
    put(sam,parsed)
    put(info,encode(rec))
    return rec

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--only",help="Inspect a single accession")
    opts = parser.parse_args()
    if not 1 <= opts.workers <= 10: parser.error("--workers must be between 1 and 10")
    root = opts.folder
    for sub in [root,root/"headers",root/"records"]: sub.mkdir(parents=True,exist_ok=True)
    rows = get_metadata(root)
    if opts.only:
        rows=[r for r in rows if r["run_accession"]==opts.only]
        if len(rows)!=1: raise ValueError("Accession missing from ENA project")
    errors,records = {},[]
    with ThreadPoolExecutor(max_workers=opts.workers) as pool:
        jobs={pool.submit(inspect,row,root):row["run_accession"] for row in rows}
        for job in as_completed(jobs):
            try:
                records.append(job.result())
            except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as exc:
                errors[jobs[job]]=str(exc)[:600]
            if (len(records)+len(errors)) % 50 == 0:
                print(f"Decoded {len(records)} headers, {len(errors)} errors",flush=True)
    if errors:
        put(root/"failures.json",encode(errors))
        raise RuntimeError(f"{len(errors)} failed headers; retry using the same directory")
    if opts.only:
        print(json.dumps(records[0],indent=2))
        return
    records.sort(key=lambda r:r["run"])
    versions,programs,patterns = Counter(),Counter(),Counter()
    for rec in records:
        ops=[(p["program"],p["version"]) for p in rec["biobambam2"]]
        versions.update({str(v) for _,v in ops})
        programs.update({n+" "+str(v) for n,v in ops})
        patterns[tuple(n+" "+str(v) for n,v in ops)] += 1
    result = {"status":"PASS","project":PROJECT,"ena_metadata":METADATA,
              "metadata_sha256":sha((root/"ena-runs.json").read_bytes()),
              "runs":len(rows),"unique_samples":len({r["sample"] for r in records}),
              "library_strategies":dict(Counter(r["library_strategy"] for r in rows)),
              "species":dict(Counter(r["scientific_name"] for r in rows)),
              "sequence_dictionaries":dict(Counter(r["dictionary_sha256"] for r in records)),
              "per_run_program_versions":dict(sorted(programs.items())),
              "runs_with_each_biobambam2_version":dict(sorted(versions.items())),
              "runs_without_identified_biobambam2":sum(not r["biobambam2"] for r in records),
              "program_patterns":[{"runs":n,"programs":list(p)} for p,n in sorted(patterns.items())],
              "header_bytes":sum(r["cram_header_bytes"] for r in records),
              "scope":"Released mouse runs in this ENA project at retrieval. A deposited program record alone does not establish paper inclusion or a numerical result. Only the first CRAM container was retrieved and validated. Whole-file MD5 values come from ENA metadata."}
    put(root/"run-headers.json",encode(records))
    put(root/"census.json",encode(result))
    if (root/"failures.json").exists(): (root/"failures.json").unlink()
    print(json.dumps(result,sort_keys=True))


if __name__ == "__main__":
    main()
