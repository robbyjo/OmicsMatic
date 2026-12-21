#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export Open Targets 26.12 lead signals for named GWAS studies or replay the exact captured responses."""
import argparse
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
import urllib.error
import urllib.request
import zipfile

# https://community.opentargets.org/t/platform-graphql-api-changes/2143
API = "https://api.2612.platform.opentargets.org/graphql"
VERSION = "26.12"
QUERY = """query UKBGwas($study: String!, $index: Int!) {
  meta { dataVersion { year month } }
  study(studyId: $study) {
    id traitFromSource publicationDate diseases { id name }
    credibleSets(page: {index: $index, size: 100}) {
      count rows {
        credibleSetId studyId studyType leadVariantId chromosome leadPosition
        leadPValueMantissa leadPValueExponent
      }
    }
  }
}"""
PAGE = 100
LIMIT = 1_048_576
MAX_PAGES = 500
HEADER = ("chrom", "pos", "id", "study", "p", "term")
WARNING = (
    "This is a bounded comparison of selected GWAS studies on GRCh38 from Open Targets 26.12. "
    "The authors' historical reference snapshot is unknown. Absence cannot establish novelty. "
    "Study mappings expand to all supplied terms. Compare only confirmed trait mappings. "
    "Apply significance and date criteria downstream. The same study can appear in the GWAS Catalog. "
    "Inspect audit.tsv for omitted or repeated signals and keep the archive for reproducible replay."
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode()


def request(study, index):
    return encode({"query": QUERY, "variables": {"study": study, "index": index}})


def download(data):
    req = urllib.request.Request(API, data=data, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=90) as response:
        require(response.geturl() == API, "Unexpected endpoint. Verify the pinned release.")
        return response.read(LIMIT + 1)


def validate_studies(studies):
    require(isinstance(studies, list) and 1 <= len(studies) <= 100, "Supply 1 to 100 public study IDs")
    for s in studies:
        require(isinstance(s, str) and re.fullmatch(r"[a-zA-Z0-9_-]{1,120}", s), "Invalid study identifier")
    require(len(set(studies)) == len(studies), "Repeated study identifier")
    return sorted(studies)


def load_page(raw, study, index):
    require(len(raw) <= LIMIT, "Oversize page")
    result = json.loads(raw, parse_float=Decimal)
    require(isinstance(result, dict) and not result.get("errors"), "GraphQL returned errors")
    data = result["data"]
    ver = data["meta"]["dataVersion"]
    require(f"{ver['year']}.{ver['month']}" == VERSION, "Wrong Open Targets release")
    source = data["study"]
    require(source and source["id"] == study, f"Check study {study}")
    page = source.pop("credibleSets")
    total, rows = page["count"], page["rows"]
    require(type(total) is int and total >= 0 and isinstance(rows, list), "Invalid result page")
    require(len(rows) == min(PAGE, total - PAGE * index), f"Incomplete page for {study} at index {index}")
    return source, total, rows


def terms(source):
    mappings = source["diseases"] or []
    require(isinstance(mappings, list), "Invalid trait mappings")
    result = set()
    for entry in mappings:
        match = re.fullmatch(r"([A-Za-z][A-Za-z0-9]*)_([A-Za-z0-9_-]+)", entry["id"])
        require(match, "Invalid ontology identifier")
        result.add(":".join(match.groups()))
    return sorted(result)


def signal(row, study):
    """Return source fields and a reason for incomplete evidence, without inventing P values."""
    require(row["studyId"] == study, "Unexpected study in page")
    if row["studyType"] != "gwas":
        return None, "NON_GWAS"
    lead, chrom, pos = row["leadVariantId"], row["chromosome"], row["leadPosition"]
    if not lead or not chrom or pos is None:
        return None, "NO_LEAD"
    chrom = chrom.removeprefix("chr")
    if not re.fullmatch(r"(?:[1-9]|1[0-9]|2[0-2]|X|Y)", chrom):
        return None, "UNSUPPORTED_CHROM"
    require(type(pos) is int and pos > 0, "Expected positive lead position")
    require(lead.startswith(f"{chrom}_{pos}_") and not any(c.isspace() for c in lead),
            "Lead variant and coordinate disagree")
    mantissa, exponent = row["leadPValueMantissa"], row["leadPValueExponent"]
    if mantissa is None or exponent is None:
        return None, "NO_P"
    require(type(mantissa) in (int, Decimal) and Decimal(mantissa).is_finite()
            and type(exponent) is int and -999999 <= exponent <= 0, "Invalid lead P value components")
    if mantissa == 0:
        return None, "ZERO_P"
    require(0 < mantissa < 10 and (exponent < 0 or mantissa <= 1), "Out-of-range lead P value")
    number = Decimal(mantissa)
    # Adjust the exponent without binary floating point or Decimal context rounding.
    sign, digits, power = number.as_tuple()
    p = Decimal((sign, digits, power + exponent))
    return (chrom, pos, lead, study, str(p)), None


def member(archive, name, raw):
    info = zipfile.ZipInfo(name)
    info.compress_type = zipfile.ZIP_DEFLATED
    archive.writestr(info, raw)


def collect(studies, live=download, replay=None):
    """Build and integrity-check a bounded snapshot. Reject changed page counts and repeated set IDs."""
    manifest = dict(release=VERSION, endpoint=API, query=QUERY, assembly="GRCh38", studies={}, pages=[])
    if replay is not None:
        require(len(replay.namelist()) == len(set(replay.namelist())), "Duplicate capture members")
        require(replay.getinfo("manifest.json").file_size <= 8 * LIMIT, "Oversize capture metadata")
        expected = json.loads(replay.read("manifest.json"))
        studies = list(expected["studies"])
    seen, outputs, audit = set(), set(), []
    capture = io.BytesIO()
    with zipfile.ZipFile(capture, "w") as archive:
        for study in validate_studies(studies):
            index = 0
            while True:
                require(len(manifest["pages"]) < MAX_PAGES, "Page limit reached. Split the named study list.")
                name = f"pages/{study}/{index}.json"
                payload = request(study, index)
                if replay is None:
                    raw = live(payload)
                else:
                    require(replay.getinfo(name).file_size <= LIMIT, "Oversize replay page")
                    raw = replay.read(name)
                metadata, total, rows = load_page(raw, study, index)
                info = dict(source=metadata, count=total)
                require(manifest["studies"].setdefault(study, info) == info,
                        f"Study metadata or count changed for {study}")
                record = dict(file=name, bytes=len(raw), sha256=sha(raw),
                              request_sha256=sha(payload), index=index, study=study)
                manifest["pages"].append(record)
                member(archive, name, raw)
                labels = terms(metadata)
                for row in rows:
                    cid = row["credibleSetId"]
                    require(re.fullmatch("[0-9a-f]{32}", cid) and cid not in seen,
                            "Invalid or duplicate credible set. Check pagination.")
                    seen.add(cid)
                    values, reason = signal(row, study)
                    if reason or not labels:
                        audit.append((study, cid, "NA", reason or "NO_TERM"))
                        continue
                    for label in labels:
                        hit = values + (label,)
                        audit.append((study, cid, label, "DUPLICATE" if hit in outputs else "EXPORTED"))
                        outputs.add(hit)
                index += 1
                if index * PAGE >= total:
                    break
        if replay is not None:
            require(manifest == expected, "Capture contents disagree with the pinned request or page digests")
            require(set(replay.namelist()) == set(archive.namelist()) | {"manifest.json"}, "Extra capture files")
        member(archive, "manifest.json", encode(manifest))
    require(len(seen) == sum(study["count"] for study in manifest["studies"].values()), "Coverage mismatch")
    return manifest, capture.getvalue(), sorted(outputs), sorted(audit)


def table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return sha(path.read_bytes())


def export(out, studies=None, replay=None, live=download):
    require(not out.exists() and not out.is_symlink(), "Use a new output directory")
    if replay is None:
        report, raw, hits, audit = collect(studies, live)
    else:
        require(replay.stat().st_size <= MAX_PAGES * LIMIT + 10 * LIMIT, "Oversize capture")
        raw = replay.read_bytes()
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            report, _, hits, audit = collect(None, replay=archive)
    duplicates = sum(row[-1] == "DUPLICATE" for row in audit)
    counts = dict(sets=sum(item["count"] for item in report["studies"].values()), hits=len(hits),
                  audit=len(audit), omitted=len(audit) - len(hits) - duplicates, duplicates=duplicates)
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "complete"
        dest.mkdir()
        (dest / "capture.zip").write_bytes(raw)
        report.update(capture_sha256=sha(raw), counts=counts, status="PASS" if hits else "NO_RESULT",
                      hits_sha256=table(dest / "hits.tsv", HEADER, hits),
                      audit_sha256=table(dest / "audit.tsv", ("study", "credibleSetId", "term", "status"), audit))
        (dest / "manifest.json").write_bytes(encode(report))
        warnings = ("NO_RESULT. Check study type, mappings and available lead statistics.\n\n" if not hits else "")
        (dest / "WARNINGS.md").write_text(warnings + WARNING + "\n", encoding="utf-8", newline="\n")
        dest.rename(out)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--studies", nargs="+", help="Explicit public IDs, e.g. GCST002227 GCST002461")
    source.add_argument("--replay", type=Path, help="Read a previous capture.zip offline")
    parser.add_argument("--out", required=True, type=Path, help="New folder for tables, capture, manifest and warnings")
    args = parser.parse_args()
    try:
        result = export(args.out, args.studies, args.replay)
        print(result["status"], result["counts"])
        print("WARNING.", WARNING, file=sys.stderr)
    except (FileNotFoundError, urllib.error.URLError, TimeoutError) as exc:
        print("SKIP3. Check access to the pinned service, capture and output parent.", exc, file=sys.stderr)
        return 3
    except (ValueError, TypeError, AttributeError, OSError, KeyError, ArithmeticError, zipfile.BadZipFile) as exc:
        print("FAIL2. Check the release, input IDs, result completeness and output destination.", exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
