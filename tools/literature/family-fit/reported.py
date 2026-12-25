#!/usr/bin/env python3
"""Check a bounded prefix of each P173 primary summary file against the reported cohort sizes."""
# SPDX-License-Identifier: GPL-3.0-or-later
import csv
import hashlib
import io
import json
import struct
import sys
import urllib.request
import zlib

RECORD = "https://zenodo.org/api/records/13998835"
NAME = "hannah_smith_metabolic_traits.zip"
BYTES = 426161992
MD5 = "md5:08cfe61bbbbd5fc9d3148a5158f243c0"
# Local ZIP header offsets, trait and expected number of participants in the public summary.
FILES = [(0, "Glucose", 17908), (70720397, "HDL_cholesterol", 18225),
         (141896707, "Total_cholesterol", 18270), (212732376, "bmi", 17304),
         (284031523, "body_fat", 17304), (355098394, "whr", 17304)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify():
    with urllib.request.urlopen(RECORD, timeout=60) as response:
        meta = json.load(response)
    matches = [f for f in meta["files"] if f["key"] == NAME]
    require(len(matches) == 1 and matches[0]["size"] == BYTES and matches[0]["checksum"] == MD5,
            "Different archive metadata")
    url = RECORD + "/files/" + NAME + "/content"
    results = {}
    for start, trait, n in FILES:
        span = f"{start}-{start + 4095}"
        request = urllib.request.Request(url, headers={"Range": "bytes=" + span, "Accept-Encoding": "identity"})
        with urllib.request.urlopen(request, timeout=60) as response:
            require(response.status == 206 and response.headers.get("Content-Range") == f"bytes {span}/{BYTES}",
                    "Expected exact byte range " + span)
            prefix = response.read(4097)
        require(len(prefix) == 4096 and prefix.startswith(b"PK\x03\x04") and
                struct.unpack_from("<H", prefix, 8)[0] == 8, "Expected a ZIP deflate member")
        length, extra = struct.unpack_from("<HH", prefix, 26)
        member = prefix[30:30 + length].decode("ascii")
        require(member == f"Hannah_Smith_{trait}_OSCA_EWAS.csv", "Unexpected member " + member)
        plain = zlib.decompressobj(-15).decompress(prefix[30 + length + extra:], 1024 * 1024)
        complete = plain[:plain.rfind(b"\n") + 1].decode("utf-8")
        rows = list(csv.DictReader(io.StringIO(complete)))
        require(len(rows) >= 90, "Insufficient complete records")
        for i, row in enumerate(rows, 1):
            require(None not in row and int(row[""]) == i and row["Probe"] and int(row["NMISS"]) == n,
                    "Check sample count in " + member)
        results[trait] = dict(member=member, range_inclusive=span, prefix_sha256=hashlib.sha256(prefix).hexdigest(),
                              complete_rows=len(rows), reported_n=n)
    return dict(url=url, publisher_checksum=MD5, publisher_size=BYTES, whole_archive_verified=False,
                rows_checked=sum(r["complete_rows"] for r in results.values()), summaries=results)


if __name__ == "__main__":
    try:
        print(json.dumps(verify(), indent=2))
    except (OSError, UnicodeError, ValueError, KeyError, TypeError, csv.Error, struct.error, zlib.error) as err:
        sys.exit(f"FAIL2. {err}. Check network access, archive metadata and the original article before retrying.")
