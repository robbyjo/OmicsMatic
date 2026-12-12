#!/usr/bin/env python3
"""Export Spyrrow 0.1's published human ligand–receptor rows in their original order."""
import argparse
import hashlib
import io
import os
from pathlib import Path
import pickle
import pickletools
import sys
import tempfile
from urllib.request import urlopen
from urllib.error import URLError

REVISION = "18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77"
DATABASE = "CellChatDB_cellphoneDB_iTALK.pickle"
BASE = f"https://raw.githubusercontent.com/liuyunho/Spyrrow/{REVISION}/spyrrow/commu/database/"
SHA256 = "21bd16623a9e2df9fc58c902dd524ee0bda1f193952ed3d74dab509f78d26c11"
SIZE = 62871
DATA_OPCODES = {"PROTO", "FRAME", "EMPTY_LIST", "MEMOIZE", "MARK", "SHORT_BINUNICODE", "APPENDS", "STOP"}


class DataOnly(pickle.Unpickler):
    def find_class(self, module, name):
        raise ValueError("The reference contains a non-data object")

    def persistent_load(self, pid):
        raise ValueError("The reference contains a persistent object")


def read_pairs(data, expected_sha, expected_count):
    if hashlib.sha256(data).hexdigest() != expected_sha:
        raise ValueError("Reference SHA-256 mismatch. Restore the recorded upstream revision.")
    if any(op.name not in DATA_OPCODES for op, _, _ in pickletools.genops(data)):
        raise ValueError("Unexpected reference encoding")
    stream = io.BytesIO(data)
    values = DataOnly(stream).load()
    if (stream.read(1) or type(values) is not list or len(values) != 2 or
            any(type(axis) is not list or len(axis) != expected_count for axis in values)):
        raise ValueError("Reference axes differ from the pinned release")
    for axis in values:
        for symbol in axis:
            if (type(symbol) is not str or not symbol or any(c in symbol for c in "\t\r\n")):
                raise ValueError("Invalid reference symbol")
    return list(zip(*values))


def tsv(rows):
    lines = ["ligand\treceptor\n"]
    lines.extend(f"{ligand}\t{receptor}\n" for ligand, receptor in rows)
    return "".join(lines).encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="An offline copy of the original 62,871-byte database")
    parser.add_argument("--out", type=Path, required=True, help="A new uncompressed TSV file")
    args = parser.parse_args()
    dest = args.out.absolute()
    try:
        if dest.suffix.lower() != ".tsv":
            raise ValueError("Choose a new .tsv output file")
        if dest.exists():
            raise FileExistsError(f"Output exists: {dest}")
        if args.input is None:
            with urlopen(BASE + DATABASE, timeout=60) as source:
                data = source.read(SIZE + 1)
        else:
            with args.input.open("rb") as source:
                data = source.read(SIZE + 1)
        result = tsv(read_pairs(data, SHA256, 4028))
        with tempfile.TemporaryDirectory(dir=dest.parent) as stage:
            tmp = Path(stage) / "reference.tsv"
            tmp.write_bytes(result)
            os.link(tmp, dest)
        print(f"Exported 4028 source rows to {dest} (SHA-256 {hashlib.sha256(result).hexdigest()})")
        return 0
    except (URLError, FileNotFoundError) as ex:
        print(f"SKIP3. {ex}. Supply the pinned database with --input and an existing output parent.", file=sys.stderr)
        return 3
    except (OSError, ValueError, pickle.UnpicklingError) as ex:
        print(f"FAIL2. {ex}. Check the source and choose a new .tsv output file.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
