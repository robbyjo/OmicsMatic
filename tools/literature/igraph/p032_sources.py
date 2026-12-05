"""Fetch the two public P032 figure workbooks and their figure scripts, with optional GCS readback."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/igraph/P032-figure-graphs-v1/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/"
ARTICLE = "https://doi.org/10.1038/s41586-024-08314-y"
CODE = "https://doi.org/10.5281/zenodo.13924126"
ARCHIVE = "https://zenodo.org/api/records/13924126/files/Main_figure_scripts.zip/content"
ZIP_SHA = "f2c74e65c0f6dc980ac47c0f4ce9ac4ab30c96b8e427754d4191840454038ee3"
BOOKS = {
    "41586_2024_8314_MOESM5_ESM.xlsx": (16268, "ed82b1a177a4370c9ebd02f83f942b1b48e66fe3372c62931d4b3d13ad200c81"),
    "41586_2024_8314_MOESM6_ESM.xlsx": (396215, "6c3e51a437e060da34f11190587c06d7ee03e11b6edf99749aa63bdf94d4856f"),
}
SCRIPTS = {
    "Main_figure_scripts/Main_Fig3b-c_pseudobulk_directed_network_plots_regualtors.R": "f906378140b0a666c20dbaec0d316ee5f4a520a95e785683ca80c975d0170afe",
    "Main_figure_scripts/Main_Fig4d_directed_network_plots_MED_rnaseq.R": "2ecfdf716124e9aa87057a92e8bd5d7879ea2a037c38d4af306cac5ad3ff8b14",
}


def get(url):
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic source audit"}), timeout=90) as handle:
        return handle.read()


def source_files():
    for name, (size, digest) in BOOKS.items():
        data = get(PMC + name)
        if len(data) != size:
            raise ValueError("Unexpected workbook size: " + name)
        yield name, data, dict(source=PMC + name, publication=ARTICLE, sha256=digest)
    record = json.loads(get("https://zenodo.org/api/records/13924126"))
    if record["metadata"]["license"]["id"] != "cc-by-4.0":
        raise ValueError("Zenodo license differs")
    original = get(ARCHIVE)
    if len(original) != 54404 or hashlib.sha256(original).hexdigest() != ZIP_SHA:
        raise ValueError("Zenodo source archive differs")
    with ZipFile(io.BytesIO(original)) as zipped:
        for member, digest in SCRIPTS.items():
            yield Path(member).name, zipped.read(member), dict(source=ARCHIVE, publication=CODE, archive_member=member,
                archive_sha256=ZIP_SHA, sha256=digest)


def prepare(directory, mirror):
    directory.mkdir(exist_ok=True, parents=True)
    rows = []
    for name, data, source in source_files():
        if hashlib.sha256(data).hexdigest() != source["sha256"]:
            raise ValueError("Changed public original: " + name)
        local = directory / name
        if local.exists():
            if local.read_bytes() != data:
                raise ValueError("Refusing to replace a different local input: " + name)
        else:
            with local.open("xb") as output:
                output.write(data)
        row = dict(**source, bytes=len(data), title=name, license="CC BY 4.0")
        if mirror:
            from pinned_reference import mirror_original
            row = mirror_original(local, name, row, PREFIX)
        rows.append(row)
    return dict(paper="P032", credits="Arce et al. (2024), Central control of dynamic gene circuits governs T cell rest and activation; author code deposit by Maya Arce.",
                license_url="https://creativecommons.org/licenses/by/4.0/", objects=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--mirror", action="store_true")
    args = cli.parse_args()
    print(json.dumps(prepare(args.directory, args.mirror), indent=2))
