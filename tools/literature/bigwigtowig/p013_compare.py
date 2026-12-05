"""Verify the two UCSC exports against the packaged native export for study P013."""
import argparse
import hashlib
import json
from pathlib import Path

from p013_track import NAME, SHA, SIZE, census

EXPECTED_TEXT = "632c428d14fc50cee4b857ba72fbd9eef2555d2e8d7d05e9807d5c3df910401f"
EXPECTED_JAR = "2b36e6697e0572bc1d8571717770e9edd6dd83df53da3235bea8ebc5a5f0a070"
EXPECTED_UCSC = {
    "v479": "10e7002c1aa9ffdbce6872abac75f87655476b6aeffa6d3eca89e70e6f2d29d7",
    "v506": "fe8db32ac5893ceec571448784531717503a266179451482f7a2072909f31c7a",
}


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(work, results, tools):
    files = {"v479": tools / "v479/bigWigToWig", "v506": tools / "current/bigWigToWig"}
    executables = {name: sha256(path) for name, path in files.items()}
    if executables != EXPECTED_UCSC or sha256(tools / "adapter.jar") != EXPECTED_JAR:
        raise ValueError("Different native or original executable")
    track = work / NAME
    if track.stat().st_size != SIZE or sha256(track) != SHA:
        raise ValueError("Different source signal track")
    original = results / "original-v479.wig.gz"
    counts = census(original)
    if json.loads((work / "original-census.json").read_text()) != counts:
        raise ValueError("Independent repeat of original interval census differs")
    digests = {
        "original_v479": counts["sha256"],
        "original_v506": (work / "current-text.sha256").read_text().split()[0],
        "packaged_java": sha256(work / "baseline.wig"),
    }
    if set(digests.values()) != {EXPECTED_TEXT} or (work / "baseline.wig").stat().st_size != counts["bytes"]:
        raise ValueError("Whole-track outputs differ")
    return dict(paper="P013", geo_series="GSE201852", input=NAME, source_sha256=SHA,
                upstream_sha256=executables, jar_sha256=EXPECTED_JAR,
                output_sha256=digests, exact_three_way_text_match=True,
                canonical_gzip_sha256=sha256(original), canonical_gzip_bytes=original.stat().st_size,
                census=counts, coverage_scope="One baseline study track and the bigWigToWig conversion step.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "results", "tools", "receipt"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    args.receipt.write_text(json.dumps(compare(args.work, args.results, args.tools), indent=2) + "\n", encoding="utf-8")
