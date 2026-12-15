"""Check cells and saved outputs cited from a source-pinned author notebook PDF."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(value):
    return hashlib.sha256(value).hexdigest()


def verify_pdf_observation(row, source, cache):
    page = source["page"]
    url = f"https://raw.githubusercontent.com/{source['repository']}/{source['commit']}/{quote(source['source_path'], safe='/')}#page={page}"
    require(row["evidence_kind"] == "released analysis code" and row["source_url"] == url
            and page >= 1 and len(source["git_blob"]) == 40 and len(source["commit"]) == 40,
            "Invalid notebook PDF locator")
    require(source["anchors"] and row["anchor"] == source["anchors"][0]
            and digest("\n".join(source["anchors"]).encode()) == row["source_span_sha256"],
            "Notebook PDF anchors changed")
    if cache is None:
        return
    from pypdf import PdfReader

    pdf = cache / source["source_file"]
    raw = pdf.read_bytes()
    require(digest(raw) == source["sha256"] and len(raw) == source["bytes"]
            and hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() == source["git_blob"],
            "Notebook PDF bytes changed")
    pages = PdfReader(pdf).pages
    for item in [{"page": page, "anchors": source["anchors"]}, *source["supporting_pages"]]:
        text = " ".join(pages[item["page"] - 1].extract_text(extraction_mode="layout").split())
        require(all(anchor in text for anchor in item["anchors"]), "Notebook PDF code or output changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", required=True, type=Path, help="Directory containing the original notebook PDF.")
    parser.add_argument("observations", nargs="+", type=Path, help="One or more paper-use JSON files.")
    args = parser.parse_args()
    checked = 0
    for manifest in args.observations:
        for item in json.loads(manifest.read_text(encoding="utf8")):
            if item["source"]["kind"] == "git-pdf":
                verify_pdf_observation(item["observation"], item["source"], args.source_dir)
                checked += 1
    if not checked:
        parser.error("No notebook PDF observations were present in the supplied manifests.")
    print(f"Verified {checked} original notebook citations.")
