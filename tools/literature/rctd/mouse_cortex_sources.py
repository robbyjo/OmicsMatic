"""Download and verify the public P055 global score matrix and Figure 1b analysis inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from adrenal_references import download, file_digest
from archive_mouse import mirror, PREFIX

DATA = {
    "Bead_Mapping_Matrix.qs": ("1-6dZtGkfCMGWN1AHAHQiJYj9oWdnsRsn", 1702752065),
    "Bead_Metadata.qs": ("1-2zOIjuc3sFxxgROTQPhTc6gixPzHGb6", 856526105),
    "23_Cortex_L1L6pct.qs": ("1-JCVXTBfNfrkarSNa8eE_GnC8bnKHAbl", 28464712),
    "Ex_plot_data.qs": ("1-DgbOZKohY6e1J_Nyh_ZwYkDJOo6ByFf", 286521),
    "CellType_Metadata.tsv": ("1STycbWXx-LnYjPgHuHhgKd5AOb6gj83B", 884405),
}
SOURCE = "https://github.com/MacoskoLab/brain-atlas/blob/fed9a9ee177a9720aa34d06faa7f3eadf0895b94/figures/main_figures/D13_Cortex.forExport.Rmd"


def archive(root, name):
    file_id, size = DATA[name]
    url = f"https://drive.usercontent.google.com/download?id={file_id}&export=download&confirm=t"
    receipt = root / (name + ".download.json")
    if receipt.exists():
        row = json.loads(receipt.read_bytes())
        if (row["file"], row["source"], row["bytes"]) != (name, url, size) or file_digest(root / name) != row["sha256"]:
            raise ValueError("Previous download does not match " + name)
    else:
        row = download(root, (name, url, size))
        with receipt.open("x") as stream:
            json.dump(row, stream, indent=2)
    saved = mirror(root, (name, {"source_url": url, "last_modified": row["last_modified"], "author_analysis": SOURCE}),
                   destination=PREFIX)
    if (saved["bytes"], saved["sha256"]) != (size, row["sha256"]):
        raise ValueError("Input and mirrored bytes differ: " + name)
    return saved


def archive_paper(directory):
    name = "P055-article.pdf"
    source = "https://www.nature.com/articles/s41586-023-06818-7.pdf"
    expected = "3c4022021f47d6af2122246f39616a87efd92dc3980f67cde3902f6e49db1331"
    path = directory / name
    if not path.exists():
        download(directory, (name, source, 19781912))
    if path.stat().st_size != 19781912 or file_digest(path) != expected:
        raise ValueError("Unexpected Nature article PDF.")
    result = mirror(directory, (name, dict(source_url=source, doi="10.1038/s41586-023-06818-7",
                   authors="Langlieb et al.", title="The molecular cytoarchitecture of the adult mouse brain",
                   license="https://creativecommons.org/licenses/by/4.0/", role="Publisher Figure 1b axis label reference")),
                   destination=PREFIX)
    if result["sha256"] != expected:
        raise ValueError("Archived Nature paper differs.")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--paper-only", action="store_true", help="Mirror the publisher PDF used for the independent Figure 1b axis check.")
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a fresh receipt.")
    args.directory.mkdir(exist_ok=True, parents=True)
    if args.paper_only:
        files = [archive_paper(args.directory)]
    else:
        with ThreadPoolExecutor(3) as pool:
            files = list(pool.map(lambda name: archive(args.directory, name), DATA))
    with args.receipt.open("x") as stream:
        json.dump(dict(paper="P055", doi="10.1038/s41586-023-06818-7", objects=files), stream, indent=2)
        stream.write("\n")
