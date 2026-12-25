# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify a local PubChem audit against its original input and two offline PUG snapshots."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import hashlib
import io
import json
from pathlib import Path
import re


MASS = {"monoisotopic": "MonoisotopicMass", "exact": "ExactMass", "average": "MolecularWeight"}
FIELDS = ("name_match", "formula_match", "mass_match")
CID = re.compile(r"[1-9][0-9]{0,9}")
TOL = Decimal("1e-20")


def absent(value):
    return value is None or not str(value).strip() or value == "NA"


def flag(value):
    return "NA" if value is None else str(value).lower()


def tsv(data, required):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t")
    header = reader.fieldnames or []
    if len(set(header)) != len(header) or not set(required).issubset(header):
        raise ValueError("Unexpected or duplicate TSV columns")
    result = {}
    for row in reader:
        if None in row or None in row.values() or not row["row_id"].strip():
            raise ValueError(f"Malformed TSV at line {reader.line_num}")
        if row["row_id"] in result:
            raise ValueError(f"Repeated row ID at line {reader.line_num}")
        result[row["row_id"]] = row
    if not result:
        raise ValueError("Empty TSV")
    return result


def index(data, group, field):
    records = json.loads(data, parse_float=Decimal)[group][field]
    result = {}
    for record in records:
        cid = str(record["CID"])
        if not CID.fullmatch(cid) or cid in result:
            raise ValueError("Invalid or repeated CID in reference file")
        result[cid] = record
    return result


def name_match(value, prop, info):
    if absent(value):
        return None

    def normalized(name):
        return " ".join(name.split()).lower()

    aliases = [prop.get("Title"), prop.get("IUPACName")]
    if info is not None:
        aliases.extend(info.get("Synonym") or [])
    if normalized(value) in {normalized(name) for name in aliases if not absent(name)}:
        return True
    # An absent synonym record cannot establish that the supplied name is wrong.
    return False if info is not None else None


def number(value):
    result = Decimal(str(value))
    if not result.is_finite():
        raise ValueError("Nonfinite decimal")
    return result


def compare_mass(observed, reference, tolerance):
    if absent(observed) or absent(reference):
        return None, None
    x, y = number(observed), number(reference)
    if x <= 0 or y <= 0:
        raise ValueError("Mass must be positive")
    # Allow enough digits for exact subtraction and cross multiplication.
    # Only the reported signed ppm requires division.
    with localcontext() as ctx:
        width = max(x.adjusted(), y.adjusted()) - min(x.as_tuple().exponent, y.as_tuple().exponent) + 1
        ctx.prec = max(80, width + len(tolerance.as_tuple().digits) + 8)
        scaled = (x - y) * 1_000_000
        return abs(scaled) <= tolerance * y, scaled / y


def predict(row, properties, synonyms, mass, ppm):
    cid = row["cid"]
    if not CID.fullmatch(cid):
        return "INVALID_CID", ("NA",) * 3, None
    if cid not in properties:
        return "NO_RECORD", ("NA",) * 3, None
    prop = properties[cid]
    name = name_match(row["name"], prop, synonyms.get(cid))
    formula = None
    if not absent(row["formula"]) and not absent(prop.get("MolecularFormula")):
        formula = "".join(row["formula"].split()) == "".join(prop["MolecularFormula"].split())
    agrees, deviation = compare_mass(row["mass"], prop.get(MASS[mass]), ppm)
    tests = (name, formula, agrees)
    status = "REVIEW" if False in tests else "INCOMPLETE" if None in tests else "MATCH"
    return status, tuple(map(flag, tests)), deviation


def compare(input_tsv: Path, records_dir: Path, audit_dir: Path, mass="monoisotopic", ppm="5"):
    tolerance = number(ppm)
    if tolerance < 0:
        raise ValueError("Negative ppm tolerance")
    files = {"input": input_tsv, "properties.json": records_dir / "properties.json",
             "synonyms.json": records_dir / "synonyms.json", "audit.tsv": audit_dir / "audit.tsv"}
    data = {key: path.read_bytes() for key, path in files.items()}
    rows = tsv(data["input"], ["row_id", "cid", "name", "formula", "mass"])
    audit = tsv(data["audit.tsv"], ["row_id", "cid", "status", *FIELDS, "mass_ppm"])
    if rows.keys() != audit.keys():
        raise ValueError("Input and output row sets differ")
    properties = index(data["properties.json"], "PropertyTable", "Properties")
    synonyms = index(data["synonyms.json"], "InformationList", "Information")
    statuses = Counter()
    signatures = Counter()
    fields = {field: Counter() for field in FIELDS}
    valid_cids = set()
    for position, (key, row) in enumerate(rows.items(), 1):
        actual = audit[key]
        if CID.fullmatch(row["cid"]):
            valid_cids.add(row["cid"])
        status, tests, expected = predict(row, properties, synonyms, mass, tolerance)
        for column, value in zip(("cid", "status", *FIELDS), (row["cid"], status, *tests)):
            if actual[column] != value:
                raise ValueError(f"Mismatch in {column} at input record {position}")
        if expected is None:
            ok = actual["mass_ppm"] == "NA"
        else:
            with localcontext() as ctx:
                ctx.prec = 80
                delta = abs(number(actual["mass_ppm"]) - expected)
                ok = delta <= max(TOL, abs(expected) * TOL)
        if not ok:
            raise ValueError(f"Mismatch in mass_ppm at input record {position}")
        statuses[status] += 1
        signatures["/".join(tests)] += 1
        for field, value in zip(FIELDS, tests):
            fields[field][value] += 1
    return {"rows": len(rows), "distinct_valid_cids": len(valid_cids),
            "distinct_raw_cids": len({r["cid"] for r in rows.values()}),
            "status": statuses, "fields": fields, "name_formula_mass": signatures,
            "sha256": {key: hashlib.sha256(blob).hexdigest() for key, blob in data.items()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_tsv", type=Path)
    parser.add_argument("records_dir", type=Path)
    parser.add_argument("audit_dir", type=Path)
    parser.add_argument("--mass", choices=MASS, default="monoisotopic")
    parser.add_argument("--ppm", default="5")
    args = parser.parse_args()
    print(json.dumps(compare(**vars(args)), indent=2, sort_keys=True))
