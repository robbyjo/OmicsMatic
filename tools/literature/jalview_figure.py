"""Read ED Fig. 7a (DOI 10.1038/s41586-025-09834-x) from the frozen manuscript PDF."""
import argparse
import hashlib
from pathlib import Path

PDF_SHA = "6fcaef5e994214c593fbd8c43fa1b7f98febe5861ba345da7581413f988358e2"
# Visual transcription of the first 19 displayed columns, in printed row order.
ROWS = {
    "S.cerevisiae": "MRAFSAATVRATTRKSFIP",
    "S.pastorianus": "MRAFSAATVRATTRKSFIP",
    "S.kudriavzevii": "MRAFSAATVRATTRKSFIP",
    "S.mikatae": "MRAFSAATVRATTRKSFIP",
    "S.jurei": "MRAFSAATVRATTRKSFIP",
    "S.paradoxus": "MRAFSAATVRATTRKSFVP",
    "S.arboricola": "MRAFSAATVRATTRKSFIP",
    "S.uvarum": "MRAFAAATIRTTTRKSYLP",
    "S.bayanus": "MRAFTAATMRATSRKSFVQ",
    "S.eubayanus": "MRAFTAATMRATSRKSFVQ",
}


def extract(pdf, directory):
    from pypdf import PdfReader
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("This extraction requires PMC7618714.1.pdf")
    page = PdfReader(pdf).pages[30]
    image = max((item.image for item in page.images), key=lambda item: item.width).convert("RGB")
    if image.size != (1496, 2099) or any(len(row) != 19 for row in ROWS.values()):
        raise ValueError("Figure dimensions or transcription changed")
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "mge1.fa").open("w", newline="\n") as fasta:
        for name, row in ROWS.items():
            fasta.write(f">{name}\n{row}\n")
    with (directory / "mge1-figure-scores.tsv").open("w", newline="\n") as scores:
        scores.write("column\tplotted_score\n")
        for index in range(19):
            x = round(119.3 + 7.30 * index)
            for y in range(177, 216):
                red, green, blue = image.getpixel((x, y))
                if min(red, green) > 110 and max(red, green) - blue > 75:
                    break
            else:
                raise ValueError(f"Missing bar in column {index + 1}")
            # In this raster the baseline is y=216 and each score unit spans 3 pixels.
            scores.write(f"{index + 1}\t{round((216 - y) / 3)}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    extract(args.pdf, args.directory)
