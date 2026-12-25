#!/usr/bin/env python3
"""Fetch and audit the six P173 20-PC EWAS summaries. Requires Python 3.11+."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import array
import csv
import hashlib
import http.client
import json
import math
from pathlib import Path
import statistics
import sys
import time
import urllib.request
import zipfile

RECORD = "https://zenodo.org/api/records/13998835"
NAME = "hannah_smith_metabolic_traits.zip"
URL = RECORD + "/files/" + NAME + "/content"
SIZE = 426161992
MD5 = "08cfe61bbbbd5fc9d3148a5158f243c0"
TRAITS = ("Glucose", "HDL_cholesterol", "Total_cholesterol", "bmi", "body_fat", "whr")
FIELDS = ["", "Chr", "Probe", "bp", "Gene", "Orientation", "b", "se", "p", "NMISS",
          "beta_INF", "P_INF", "se_INF"]
THRESHOLD = 3.6e-8


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def fetch(path):
    with urllib.request.urlopen(RECORD, timeout=60) as response:
        record = json.load(response)
    matches = [f for f in record["files"] if f["key"] == NAME]
    require(len(matches) == 1 and matches[0]["size"] == SIZE and matches[0]["checksum"] == "md5:" + MD5,
            "Zenodo release or checksum changed")
    with path.open("xb") as output:
        for attempt in range(4):
            offset = output.tell()
            try:
                headers = {"Accept-Encoding": "identity"}
                if offset:
                    headers["Range"] = f"bytes={offset}-{SIZE - 1}"
                request = urllib.request.Request(URL, headers=headers)
                with urllib.request.urlopen(request, timeout=180) as response:
                    if offset:
                        require(response.status == 206 and
                                response.headers.get("Content-Range") == f"bytes {offset}-{SIZE - 1}/{SIZE}",
                                "Server did not resume at the requested archive offset")
                    else:
                        require(response.status == 200, "Expected a complete ZIP response")
                    while block := response.read(1024 * 1024):
                        require(output.tell() + len(block) <= SIZE, "Oversized ZIP response")
                        output.write(block)
                if output.tell() == SIZE:
                    break
                raise OSError("Truncated ZIP response")
            except (OSError, http.client.HTTPException) as error:
                if attempt == 3 or output.tell() == SIZE:
                    raise
                print(f"Transfer interrupted at byte {output.tell()}. Retrying. {error}", file=sys.stderr)
                time.sleep(2 ** attempt)
    require(path.stat().st_size == SIZE and digest(path, "md5") == MD5, "Archive integrity check failed")


def extract(path):
    names = {trait: f"Hannah_Smith_{trait}_OSCA_EWAS_20methPCs.csv" for trait in TRAITS}
    with zipfile.ZipFile(path) as archive:
        all_names = archive.namelist()
        for trait, name in names.items():
            require(all_names.count(name) == 1, "Missing or duplicated ZIP member " + name)
            entry = archive.getinfo(name)
            require(0 < entry.file_size < 120_000_000, "Unexpected member size " + name)
            output = path.parent / name
            # Reading to EOF verifies the ZIP CRC. Check the resulting file independently.
            sha = hashlib.sha256()
            with archive.open(entry) as source, output.open("xb") as sink:
                while block := source.read(1024 * 1024):
                    sha.update(block)
                    sink.write(block)
            require(output.stat().st_size == entry.file_size and digest(output) == sha.hexdigest(),
                    "Extracted bytes differ from ZIP member " + name)
            yield trait, output, dict(name=name, bytes=entry.file_size, sha256=sha.hexdigest(),
                                      crc32=f"{entry.CRC:08x}", compressed_bytes=entry.compress_size)


def audit(path):
    bias = array.array("d")
    inflation = array.array("d")
    metrics = ("b", "se", "p", "NMISS", "beta_INF", "P_INF", "se_INF")
    missing = {key: 0 for key in metrics}
    omitted, significant, raw_significant, total, max_p_error = 0, 0, 0, 0, 0.0
    n_min, n_max = math.inf, 0
    zero_p, zero_adjusted_p = 0, 0
    with path.open("r", newline="", encoding="utf-8") as source:
        rows = csv.reader(source, strict=True)
        require(next(rows, None) == FIELDS, f"Check {path.name} header")
        for total, row in enumerate(rows, 1):
            where = f"{path.name} row {total}"
            require(len(row) == len(FIELDS) and row[0] == str(total) and row[2],
                    "Invalid probe or index in " + where)
            missing_row = False
            for j in range(6, 13):
                if row[j] in ("NA", "NaN", ""):
                    missing[FIELDS[j]] += 1
                    missing_row = True
            if missing_row:
                omitted += 1
                continue
            b, se, p, n, beta_inf, p_inf, se_inf = values = tuple(map(float, row[6:]))
            require(all(map(math.isfinite, values)) and se > 0 and se_inf > 0 and
                    0 <= p <= 1 and 0 <= p_inf <= 1 and n > 0 and n.is_integer(),
                    "Nonfinite value, invalid SE, probability or sample count in " + where)
            n_min, n_max = min(n_min, n), max(n_max, n)
            bias.append((b - beta_inf) / se)
            inflation.append(se_inf / se)
            zero_p += p == 0
            zero_adjusted_p += p_inf == 0
            raw_significant += p < THRESHOLD
            significant += p_inf < THRESHOLD
            z = beta_inf / se_inf
            max_p_error = max(max_p_error, abs(math.erfc(abs(z) / math.sqrt(2)) - p_inf))
    require(bias and len(bias) == total - omitted, "No complete summary rows in " + path.name)
    mu, sigma = statistics.median(bias), statistics.median(inflation)
    bias_error = max(abs(v - mu) for v in bias)
    inflation_error = max(abs(v - sigma) for v in inflation)
    require(bias_error < 1e-9 and inflation_error < 1e-9 and max_p_error < 1e-9,
            "Corrected columns do not follow the common bias and inflation relationship in " + path.name)
    if omitted:
        print(f"WARNING. {path.name} has {omitted} incomplete rows. See missing_by_field in metadata.json. "
              "All rows remain in the CSV. Reported counts use complete rows only.", file=sys.stderr)
    return dict(fields=FIELDS, rows=total, complete_rows=len(bias), omitted_rows=omitted,
                missing_by_field=missing, n_min=int(n_min), n_max=int(n_max),
                bias=mu, inflation=sigma, max_bias_deviation=bias_error,
                max_inflation_deviation=inflation_error, max_adjusted_p_deviation=max_p_error,
                raw_significant=raw_significant, significant=significant,
                zero_p=zero_p, zero_adjusted_p=zero_adjusted_p)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    dest = parser.parse_args().out
    dest.mkdir(parents=True, exist_ok=True)
    require(not any(dest.iterdir()), "Select a new or empty output directory")
    path = dest / NAME
    fetch(path)
    print(f"Verified complete ZIP against the Zenodo MD5 ({SIZE} bytes).", flush=True)
    source = dict(record=RECORD, doi="10.5281/zenodo.13998835", url=URL, name=NAME, bytes=SIZE,
                  publisher_checksum="md5:" + MD5, sha256=digest(path), whole_archive_verified=True)
    members = {}
    for trait, file, info in extract(path):
        info.update(audit(file))
        members[trait] = info
        print(f"{trait}: {info['rows']} rows, {info['omitted_rows']} incomplete, "
              f"{info['significant']} corrected hits", flush=True)
    result = dict(source=source, members=members, threshold=THRESHOLD, strict_less_than=True,
                  parameter_method="Medians of (b-beta_INF)/se and se_INF/se over complete rows. "
                                   "Parameters inferred from the published correction, not fitted anew.",
                  rows=sum(m["rows"] for m in members.values()),
                  omitted_rows=sum(m["omitted_rows"] for m in members.values()))
    with (dest / "metadata.json").open("x", encoding="utf-8", newline="\n") as target:
        json.dump(result, target, indent=2, allow_nan=False)
        target.write("\n")
    print(f"PASS. Verified {len(members)} members. See metadata.json.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, csv.Error, zipfile.BadZipFile,
            http.client.HTTPException) as exc:
        sys.exit(f"FAIL2. {exc}. Do not use partial outputs. Check the source release, network access, "
                 "free space and CSV structure, then retry in an empty directory.")
