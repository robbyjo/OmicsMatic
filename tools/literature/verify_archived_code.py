"""Verify a cited code span inside a versioned Zenodo ZIP without extracting files."""
import hashlib
import re
import zipfile
from pathlib import PurePosixPath


def verify_zip_observation(row, source, cache=None):
    def check(condition, message):
        if not condition:
            raise ValueError(message)

    record = str(source["record"])
    archive = source["source_file"]
    member = source["member"]
    first, last = source["first_line"], source["last_line"]
    url = f"https://zenodo.org/records/{record}/files/{archive}"
    location = f"{member}#L{first}-L{last}"
    check(record.isdecimal() and re.fullmatch(r"[A-Za-z0-9_.-]+\.zip", archive), "Invalid archive locator")
    check(not PurePosixPath(member).is_absolute() and ".." not in PurePosixPath(member).parts
          and 1 <= first <= last, "Invalid member locator")
    check(row["source_url"] == url and row["evidence_section"] == location
          and row["evidence_kind"] == "released analysis code", "Invalid archived code citation")
    for value in (source["sha256"], source["member_sha256"], row["source_span_sha256"]):
        check(re.fullmatch("[a-f0-9]{64}", value), "Invalid archived code digest")
    if cache is None:
        return
    path = cache / archive
    with path.open("rb") as stream:
        check(hashlib.file_digest(stream, "sha256").hexdigest() == source["sha256"]
              and path.stat().st_size == source["bytes"], "Original archive bytes differ")
    with zipfile.ZipFile(path) as z:
        check(z.namelist().count(member) == 1, "Expected exactly one matching member")
        raw = z.read(member)
    check(len(raw) == source["member_bytes"] and hashlib.sha256(raw).hexdigest() == source["member_sha256"],
          "Archived analysis code changed")
    lines = raw.splitlines(keepends=True)
    span = b"".join(lines[first-1:last])
    check(last <= len(lines) and hashlib.sha256(span).hexdigest() == row["source_span_sha256"]
          and row["anchor"] in span.decode("utf8"), "Archived code span differs from the citation")
