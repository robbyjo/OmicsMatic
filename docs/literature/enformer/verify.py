"""R040 anonymous arithmetic, numeric output of the pinned Enformer example and published counts."""
import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

import numpy as np


REVISION = "11c2ab53e8afd24afa8904f22fd81b699bfbce6e"
DEEP = "https://raw.githubusercontent.com/google-deepmind/deepmind-research/" + REVISION + "/enformer/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/"
NOTE = "41586_2025_10054_MOESM1_ESM.pdf"
BOOK = "41586_2025_10054_MOESM3_ESM.xlsx"
EXAMPLE = "enformer-usage.ipynb"
PINS = {
    NOTE: "279a6a3925a0f6e81da9300233e9415b26cf6e28f2e889fda8cf14607e6bc435",
    BOOK: "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c",
    EXAMPLE: "94d8966529007fe26305b8e6e6d7cfa8e7d18b41c2a8d6d6cab8b8b26a2409ec",
}
URLS = {name: (DEEP if name == EXAMPLE else PMC) + name for name in PINS}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(folder, name):
    path = folder / name
    if path.exists():
        raw = path.read_bytes()
    else:
        with urllib.request.urlopen(URLS[name], timeout=60) as src:
            raw = src.read(5_000_001)
    if digest(raw) != PINS[name]:
        raise ValueError("Check the pinned edition and restore " + name)
    return raw


def numerical_reference(raw):
    # The only source expression used is the isolated subtraction of numeric means.
    # No notebook import, helper, or model is executed.
    lines = json.loads(raw)["cells"][18]["source"]
    assert lines[29].strip() == "class EnformerScoreVariantsRaw:"
    statement = lines[39].strip()
    assert statement == "return alt_prediction.mean(axis=1) - ref_prediction.mean(axis=1)"
    def contrast(alt_prediction, ref_prediction):
        return alt_prediction.mean(axis=1) - ref_prediction.mean(axis=1)
    return contrast


def published_column(raw):
    # Isolate only the numeric column by shared string index. No row metadata is retained.
    with zipfile.ZipFile(BytesIO(raw)) as archive:
        book = ET.fromstring(archive.read("xl/workbook.xml"))
        assert book.findall(".//{*}sheet")[16].get("name") == "TableS16"
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet17.xml"))
        indices = []
        for row in range(4, 65):
            c = sheet.find(f".//{{*}}c[@r='M{row}']")
            assert c is not None and c.get("t") == "s"
            indices.append(int(c.findtext("{*}v")))
        wanted = set(indices)
        text = {}
        with archive.open("xl/sharedStrings.xml") as f:
            index = 0
            for _, elem in ET.iterparse(f, events=("end",)):
                if elem.tag.endswith("}si"):
                    if index in wanted:
                        text[index] = "".join(elem.itertext())
                    elem.clear()
                    index += 1
        assert text[indices[0]] == "Predicted log2FC"
        return [text[i] for i in indices[1:]]


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def invoke(args, root, name, mode, text, code=0):
    src, dest = root / (name + ".tsv"), root / name
    if text is not None:
        src.write_text(text, encoding="utf-8")
    cmd = [args.java, "-jar", args.jar.resolve(), "enformer", mode, "--input", src, "--out", dest,
           "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
    assert p.returncode == code, (name, p.returncode, p.stderr[:350])
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text()
        assert not (dest / "effects.tsv").exists() and not (dest / "summary.tsv").exists()
    return dest


def synthetic(args, folder, contrast):
    # Fixed integer fixtures can be represented exactly in binary at this scale.
    matrix = [[(i * (j + 7) + j * j * 19 + 5) % 307 for j in range(8)] for i in range(256)]
    matrix.extend([[1, 2, 1, 4, 0, 0, 0, 16], [4]*8, [0]*4 + [1]*4, [1]*4 + [0]*4, [0]*8])
    header = "\t".join(side + "_" + str(j) for side in ("ref", "alt") for j in range(1, 5))
    payload = header + "\n" + "".join("\t".join(map(str, row)) + "\n" for row in matrix)
    path = invoke(args, folder, "numeric", "effects", payload)
    ref = np.array(matrix, dtype=np.float64).reshape(len(matrix), 2, 4, 1)
    upstream = contrast(ref[:, 1], ref[:, 0]).ravel()
    observed = read(path / "effects.tsv")
    assert len(observed) == len(matrix) == len(upstream)
    errors, effects = [], []
    with localcontext() as ctx:
        ctx.prec = 60
        for i, row in enumerate(observed):
            a = Decimal(sum(matrix[i][:4])) / 4
            b = Decimal(sum(matrix[i][4:])) / 4
            assert int(row["row"]) == i+1
            assert Decimal(row["mean_ref"]) == a and Decimal(row["mean_alt"]) == b
            assert Decimal(row["mean_difference"]) == b-a == Decimal(float(upstream[i]))
            if not a or not b:
                expected = "both_zero" if a == b else "zero_alternate" if a else "zero_reference"
                assert row["state"] == expected and row["log2fc"] == "NA"
                continue
            expected = (b/a).ln() / Decimal(2).ln()
            effects.append(expected)
            assert row["state"] == "finite"
            errors.append(abs(float(row["log2fc"]) - float(expected)))
    assert max(errors) < 2e-14 and len(errors) == len(matrix)-3
    summary, = read(path / "summary.tsv")
    assert int(summary["undefined"]) == 3
    for cutoff in ("0.05", "0.10"):
        assert int(summary["abs_gt_"+cutoff]) == sum(abs(e) > Decimal(cutoff) for e in effects)
    assert "zero mean" in (path / "WARNINGS.md").read_text()
    return dict(rows=len(matrix), mean_checks=2*len(matrix), upstream_contrasts=len(upstream),
                finite_log2fc=len(errors), max_absolute_error=max(errors), undefined=3)


def study(args, folder, values):
    # The note counts and the methods formula were read directly from the hash-pinned PDF.
    estimates = list(map(Decimal, values))
    assert len(values) == 60 and all(abs(v) > Decimal(".05") for v in estimates)
    above = sum(abs(v) > Decimal(".1") for v in estimates)
    tied = [s for s in values if abs(Decimal(s)) == Decimal(".1")]
    assert above == 19 and tied == ["-1.00e-01", "-1.00e-01"]
    dest = invoke(args, folder, "reported", "audit", "log2fc\n" + "\n".join(values) + "\n")
    row, = read(dest / "summary.tsv")
    assert row == {"rows":"60", "finite":"60", "undefined":"0", "abs_gt_0.05":"60",
                   "abs_eq_0.05":"0", "abs_gt_0.10":str(above), "abs_eq_0.10":str(len(tied))}
    assert "unrounded" in (dest / "WARNINGS.md").read_text()
    assert not (dest / "effects.tsv").exists()
    return dict(source="TableS16!M5:M64", published_subset=len(values), strict_above_005=60,
                strict_above_010=above, equal_010=len(tied), reported_above_010=21, reported_tested=29356,
                note="Supplementary Note 7 cites Table 15. Table S16 has the estimates. "
                     "Displayed precision cannot verify the reported count of 21.")


def main(args):
    assert fetch(args.source, NOTE).startswith(b"%PDF")
    values = published_column(fetch(args.source, BOOK))
    contrast = numerical_reference(fetch(args.source, EXAMPLE))
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        report = dict(jar_sha256=digest(args.jar.read_bytes()), upstream_sha256=PINS, urls=URLS,
                      numerical_revision=REVISION, supplement_lines="265-275 and 650-652",
                      synthetic=synthetic(args, root, contrast), study=study(args, root, values))
        invoke(args, root, "unavailable", "effects", None, 3)
        invoke(args, root, "malformed", "audit", "log2fc\n.1\nNA\n", 2)
        report["diagnostics"] = {"missing":3, "malformed":2}
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("source","java","jar","out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    main(parser.parse_args())
