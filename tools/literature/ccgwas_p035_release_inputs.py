"""Fetch private working copies of the two PGC inputs using the official Figshare checksums."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import urllib.request


RELEASES = (("BIP", 14102594, 2, 26603681), ("SCZ", 19426775, 7, 34517828))


def digest(path, algorithm):
    with path.open("rb") as data:
        result = hashlib.new(algorithm)
        for block in iter(lambda: data.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def stage_file(root, trait, article, version, file_id):
    url = "https://api.figshare.com/v2/articles/{}/versions/{}".format(article, version)
    with urllib.request.urlopen(url, timeout=45) as response:
        metadata = json.load(response)
    row, = [file for file in metadata["files"] if file["id"] == file_id]
    filename = row["name"]
    if Path(filename).name != filename:
        raise ValueError("Unexpected source filename")
    output = root / filename
    temporary = output.with_name(filename + ".partial")
    expected_size, expected_md5 = row["size"], row["computed_md5"]
    if not output.exists():
        with urllib.request.urlopen("https://api.figshare.com/v2/file/download/" + str(file_id), timeout=120) as remote, temporary.open("xb") as copied:
            for chunk in iter(lambda: remote.read(1024 * 1024), b""):
                copied.write(chunk)
        if temporary.stat().st_size != expected_size or digest(temporary, "md5") != expected_md5:
            raise ValueError("Downloaded payload differs from the release metadata for " + trait)
        os.link(str(temporary), str(output))
        temporary.unlink()
    if output.stat().st_size != expected_size or digest(output, "md5") != expected_md5:
        raise ValueError("Existing working copy differs from the release metadata for " + trait)
    return {"trait": trait, "article_id": article, "article_version": version, "file_id": file_id,
            "doi": metadata["doi"], "file": filename, "bytes": expected_size, "md5": expected_md5,
            "sha256": digest(output, "sha256"), "metadata_url": url,
            "terms": "https://pgc.unc.edu/for-researchers/download-results/"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=True, parents=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(stage_file, args.directory, *r) for r in RELEASES]
        releases = [job.result() for job in jobs]
    (args.directory / "releases.json").write_text(json.dumps(releases, indent=2) + "\n", encoding="utf8")
