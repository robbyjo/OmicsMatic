"""Audit the RCTD revision claims in the four original adrenal analysis notebooks."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile

import requests

URL = "https://zenodo.org/records/20258071/files/adrenalglandscatlas-main.zip"
SIZE = 1778635289
REVISION = "37c1dd5ff83d04663b8266f0cddba2c45becd445"
NOTEBOOKS = {
    "BasicCellDataDeconvolutionHierarchyCholeterolExtention_r.ipynb": "ae60b2eee531713a165cee4f76222c92ee9cee421c9a8ca33fcee29dd48baf0d",
    "BasicCellDataDeconvolutionHierarchy_r.ipynb": "35881a9824da099320aa5385c9ca85ead9221ef59d66cac1fae6376731c06210",
    "HierarchyReferences_r.ipynb": "bbe6daef8a96572f2dea80de2abc0e37f6cf1ba861def8a967ed6f677b543044",
    "BasicCellDataDeconvolutionHierarchySlidesNew_r.ipynb": "a9d33ecdf69a5fda4422131dfd4ddfe446c9f4f36dc958d8884e8b848bcaf3b9",
}


class RemoteZip(io.RawIOBase):
    def __init__(self):
        self.position = 0

    def seekable(self):
        return True

    def seek(self, offset, whence=0):
        self.position = (0, self.position, SIZE)[whence] + offset
        return self.position

    def tell(self):
        return self.position

    def read(self, n=-1):
        lo = self.position
        hi = SIZE - 1 if n < 0 else min(SIZE, lo + n) - 1
        if hi < lo:
            return b""
        byte_range = f"{lo}-{hi}"
        response = requests.get(URL, params={"range": byte_range},
                                headers={"Range": "bytes=" + byte_range, "Accept-Encoding": "identity"}, timeout=120)
        response.raise_for_status()
        if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {byte_range}/{SIZE}":
            raise ValueError("Zenodo returned a different range of the archive")
        if len(response.content) != hi - lo + 1:
            raise ValueError("Incomplete archive segment")
        self.position = hi + 1
        return response.content


def review():
    notebooks = {}
    with zipfile.ZipFile(RemoteZip()) as archive:
        members = archive.namelist()
        if archive.comment.decode("ascii") != REVISION or len(members) != 226:
            raise ValueError("The deposited GitLab archive changed")
        for shortname, checksum in NOTEBOOKS.items():
            member, = [n for n in members if Path(n).name == shortname]
            blob = archive.read(member)
            if hashlib.sha256(blob).hexdigest() != checksum:
                raise ValueError("Archived notebook changed: " + member)
            sources = ["".join(c["source"]) for c in json.loads(blob)["cells"] if c["cell_type"] == "code"]
            code = "\n".join(sources)
            # Some notebooks pass run.RCTD to lapply as a function argument.
            calls = re.findall(r"(?<![\w.])run\.RCTD(?![.\w])", code)
            notebooks[member] = dict(sha256=checksum, bytes=len(blob),
                                     create_RCTD_calls=len(re.findall(r"\bcreate\.RCTD\s*\(", code)),
                                     run_RCTD_function_references=len(calls),
                                     doublet_mode_argument_count=len(re.findall(r"""doublet_mode\s*=\s*['"]doublet['"]""", code)),
                                     installation_pin_lines=[line.strip() for line in code.splitlines() if
                                          re.search(r"(remotes::|devtools::|install_github|install\.packages).*spacexr",line,re.I)])
    return dict(doi="10.5281/zenodo.20258071", public_archive_url=URL, bytes=SIZE,
                md5_from_deposit="58902d856aa3b3fdbb21619e8c1b98d6", gitlab_commit=REVISION, members=len(members),
                lockfiles=[m for m in members if re.search(r"(^|/)(renv\.lock|packrat\.lock|sessionInfo.*|session[-_]info.*)$",m,re.I)],
                notebooks=notebooks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    data = review()
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2)
        stream.write("\n")
