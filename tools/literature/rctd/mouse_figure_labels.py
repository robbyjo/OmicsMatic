"""Read the 42 axis labels of panel 1b from the public Nature PDF, in top-to-bottom order."""
import argparse
import hashlib
import json
from pathlib import Path
import re

from pypdf import PdfReader


SHA256 = "3c4022021f47d6af2122246f39616a87efd92dc3980f67cde3902f6e49db1331"


def read_labels(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Figure extraction requires the identified publisher version.")
    found = []
    page = PdfReader(path).pages[1]
    def visit(text, cm, tm, font, size):
        # This PDF uses the named Helvetica "fl" ligature inside Egflam.
        label = text.strip().replace("/f_l", "fl").replace("ﬂ", "fl")
        if cm == [1, 0, 0, 1, 0, 0] and 425 < tm[4] < 500 and 540 < tm[5] < 740 and re.fullmatch(r"Ex_\w+", label):
            found.append((tm[5], label))
    page.extract_text(visitor_text=visit)
    found.sort(reverse=True)
    if len(found) != 42 or len(set(label for _,label in found)) != 42:
        raise ValueError("The 42 axis labels could not be identified.")
    return dict(doi="10.1038/s41586-023-06818-7", pdf="https://www.nature.com/articles/s41586-023-06818-7.pdf",
                pdf_sha256=SHA256, pdf_page=2, printed_page=334, panel="1b",
                top_to_bottom=[label for _,label in found])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("receipt", type=Path)
    args=parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new receipt.")
    record = read_labels(args.pdf)
    with args.receipt.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
