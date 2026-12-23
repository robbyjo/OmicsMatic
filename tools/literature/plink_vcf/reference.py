#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reduce UK Biobank's public marker annotation. No participant data."""
import argparse
from pathlib import Path
import sys
import urllib.error
import concurrent.futures
import io
import urllib.request
import time
import hashlib

qc_url="https://biobank.ndph.ox.ac.uk/ukb/ukb/auxdata/ukb_snp_qc.txt"
SIZE=371289758


def read_range(pair):
 start,stop=pair
 req=urllib.request.Request(qc_url,headers={"Range":f"bytes={start}-{stop}","User-Agent":"OmicsMatic marker table check"})
 for i in range(5):
  try:
   with urllib.request.urlopen(req,timeout=80)as response:
    if response.headers.get("Content-Range") != f"bytes {start}-{stop}/{SIZE}":
     raise ValueError("QC resource changed or byte range was unavailable")
    raw=response.read()
    if len(raw)!=stop-start+1:raise OSError("Truncated QC resource")
    return raw
  except OSError:
   if i==4:raise
   time.sleep(1+i)


def download():
 step=4<<20
 ranges=[(i,min(SIZE,i+step)-1)for i in range(0,SIZE,step)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:
  return b"".join(pool.map(read_range,ranges))


def reduced(raw):
 table=io.BytesIO(raw)
 header=table.readline().split()
 assert header[:8]==b"rs_id affymetrix_snp_id affymetrix_probeset_id chromosome position allele1_ref allele2_alt strand".split() and header[-1]==b"in_Phasing_Input"
 out=io.BytesIO()
 out.write(b" ".join(header[:8]+header[-1:])+b"\n")
 for line in table:
  r=line.split()
  assert len(r)==len(header)
  out.write(b" ".join(r[:8]+r[-1:])+b"\n")
 return out.getvalue()

RAW_SHA = "364ad445ea4f54920d04ef1a9de084273707bb788e6e6b0a1c194c96a0b4fe47"
DATA_SHA = "a7212144262ed712a5cd2bf2abb9f8e939c6646eeb4c86e4d17e24a531a336d8"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--table", type=Path, help="Local copy of ukb_snp_qc.txt (otherwise download from UKB)")
    args = parser.parse_args()
    if not __debug__ or args.out.exists():
        print("FAIL2. Use a new file and run without -O.", file=sys.stderr)
        return 2
    try:
        raw = args.table.read_bytes() if args.table else download()
        if len(raw)!=SIZE or hashlib.sha256(raw).hexdigest()!=RAW_SHA:
            raise ValueError("Resource 1955 content has changed")
        data = reduced(raw)
        if hashlib.sha256(data).hexdigest()!=DATA_SHA:
            raise ValueError("Unexpected reduced table")
        with args.out.open("xb") as dest:
            dest.write(data)
        print(f"{DATA_SHA}  {args.out}")
        return 0
    except (FileNotFoundError, urllib.error.URLError, ConnectionError, TimeoutError) as exc:
        print(f"SKIP3. Restore Resource 1955 or check connectivity and paths. {exc}", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. Verify file versions, permissions and checksums before continuing. {exc!r}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
