# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild R051 UKB height chrX slices and scaled inputs using local files only.

Place the three UKB_*.height.bgen.stats.gz files and full_chr_qc_ld_table_noMHC.txt
in one folder. Run python -B slices.py --source DIR --out NEW. Allow time to
validate ~2.4 GB of compressed data and scan 54 million records. No downloads.
"""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import md5, sha256
from io import StringIO
import json
from pathlib import Path
from typing import NamedTuple

if __package__:
    from . import prepare
else:
    import prepare


_LIST = "full_chr_qc_ld_table_noMHC.txt"
_LIST_URL = ("https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/"
             "sex_bias_analysis/data/" + _LIST)
_LIST_SHA = "40bd99e0020b6f275578af5f9124bd08233878c7e0386b6e418c1659a7b9ff47"
_SOURCE_ROWS = 18_116_736
_SLICE_ROWS = 4_393


class Pin(NamedTuple):
    record: int
    size: int
    md5: str
    sha256: str
    slice_size: int
    slice_sha256: str


# CC BY 4.0 summary statistics from the three Zenodo records cited by R051.
_PINS = {
    "female": Pin(15125257, 811601936, "1c4f8aadba77ac62a9a9dfa1ec25b829",
                  "913a5139ac63e16c7b24d90b715e0745edbfe6b185c6b5cf12654f6047244e31", 523478,
                  "67a0d41cc22c9bb8ecc95bec4b7fa5c27005c1a4d809597fda36f1f4a377005b"),
    "male": Pin(15148429, 810881901, "daa476c6d2eb417cf83e2d4d40c509be",
                "c92947a94bb8a1d5d0faddc2ba609c86440afd6f17be046b98561f7c388f4339", 523369,
                "7b6df05de7907a7dca8098196f44975b65e0c49eece8c3b8f8c612d32c574837"),
    "sex_combined": Pin(15131077, 813519174, "2b6feb560951ef6ea63ccc6834c455e6",
                        "a3759dcc1ba215da19c5a570b4b9c14fa041210e8e4b7e095e962ec0f833d2b8", 523249,
                        "424bd371d18ab000adbea6beb24958645b0d13efa3ecf00b32ea7895a1edf10c"),
}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _verify(source, pin):
    # MD5 checks the Zenodo manifest, SHA-256 checks our pinned local copy.
    a, b = md5(usedforsecurity=False), sha256()
    size = 0
    while block := source.read(1024 * 1024):
        size += len(block)
        a.update(block)
        b.update(block)
    _check((size, a.hexdigest(), b.hexdigest()) == (pin.size, pin.md5, pin.sha256),
           f"Restore the original compressed file from https://zenodo.org/records/{pin.record}")
    source.seek(0)


def _scan(stream, markers, combined):
    header = stream.readline()
    cols = header.rstrip(b"\r\n").split(b"\t")
    _check(cols[:2] == [b"SNP", b"CHR"] and b"A1FREQ" in cols, "Check the BOLT header")
    freq = cols.index(b"A1FREQ")
    selected, other, passing_other = [], set(), set()
    lines = [header]
    count = 0
    for count, line in enumerate(stream, 1):
        snp = line[:line.find(b"\t")]
        if snp not in markers:
            continue
        selected.append(snp)
        fields = line.split(b"\t")
        if fields[1] in (b"23", b"X"):
            lines.append(line)
        else:
            other.add(snp)
            if combined and prepare._keep({"SNP": snp, "A1FREQ": fields[freq].decode("ascii")}):
                passing_other.add(snp)
    return count, selected, other, passing_other, b"".join(lines)


def _cross_check(slices, other, passing_other):
    def read(sex):
        return list(csv.DictReader(StringIO(slices[sex].decode("utf-8")), delimiter="\t",
                                   quoting=csv.QUOTE_NONE))

    female, male, combined = read("female"), read("male"), read("sex_combined")
    selected_x = {row["SNP"].encode() for row in combined}
    # The natural join includes CHR. Only a combined non-X row passing MAF can
    # eliminate a chrX singleton when duplicate IDs are removed genome-wide.
    # The left join preserves at least one copy of every such non-X row.
    counts = Counter(c["SNP"] for c, _, _ in prepare._join(female, male, combined) if prepare._keep(c))
    affected = sorted(snp for snp, n in counts.items() if n == 1 and snp.encode() in passing_other)
    _check(not affected, f"Genome-wide duplicate removal would change chrX. Check SNP IDs {affected[:5]}")
    return dict(shared_ids=sorted(s.decode() for s in selected_x & other),
                shared_ids_passing_non_x_maf=sorted(s.decode() for s in selected_x & passing_other),
                affected_chrX_singletons=0)


def build(source: Path, out: Path) -> dict:
    _check(not out.exists(), f"Choose a new output directory. Already exists: {out}")
    raw = (source / _LIST).read_bytes()
    _check(sha256(raw).hexdigest() == _LIST_SHA, f"Restore the unchanged marker list from {_LIST_URL}")
    markers = {line.split()[0] for line in raw.splitlines() if line.strip()}
    slices, files, other, passing_other = {}, [], set(), set()
    order = None
    for sex, pin in _PINS.items():
        prefix = f"UKB_{sex}.height.bgen.stats"
        name = prefix + ".gz"
        with (source / name).open("rb") as archive:
            _verify(archive, pin)
            with gzip.GzipFile(fileobj=archive, mode="rb") as stream:
                count, selected, non_x, passing, data = _scan(stream, markers, sex == "sex_combined")
        _check(count == _SOURCE_ROWS, f"Unexpected BOLT record count in {name}")
        _check(len(data) == pin.slice_size and sha256(data).hexdigest() == pin.slice_sha256
               and len(data.splitlines()) == _SLICE_ROWS + 1, f"Unexpected chrX slice from {name}")
        if order is None:
            order = selected
        _check(selected == order, f"Genome-wide selected SNP order differs in {name}")
        if sex == "sex_combined":
            passing_other = passing
        other.update(non_x)
        slices[sex] = data
        files.append(dict(file=name, url=f"https://zenodo.org/records/{pin.record}", bytes=pin.size,
                          md5=pin.md5, sha256=pin.sha256, rows=count, selected_rows=len(selected)))
    cross = _cross_check(slices, other, passing_other)
    out.mkdir(parents=True, exist_ok=False)
    for sex, data in slices.items():
        with (out / f"UKB_{sex}.height.bgen.stats.chrX.tsv").open("xb") as target:
            target.write(data)
    analysis = prepare.prepare(out, out)
    audit = dict(markers=dict(file=_LIST, url=_LIST_URL, sha256=_LIST_SHA, unique=len(markers)),
                 sources=files, genome_wide_snp_order_matched=True, cross_chromosome=cross,
                 verification_scope="Full source checks above address the limitations listed by slice preparation.",
                 slice_preparation=analysis, height_sha256=sha256((out / "height.tsv").read_bytes()).hexdigest())
    with (out / "audit.json").open("x", encoding="utf-8", newline="\n") as target:
        json.dump(audit, target, ensure_ascii=False, allow_nan=False, indent=2)
        target.write("\n")
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Local originals and published marker list")
    parser.add_argument("--out", type=Path, required=True, help="New directory for three slices, height.tsv and audit.json")
    args = parser.parse_args()
    try:
        audit = build(args.source, args.out)
    except (ValueError, OSError, EOFError, csv.Error) as exc:
        parser.exit(2, f"ERROR: {exc}\nCheck the pinned inputs and use a new output directory. "
                       "Discard incomplete output before analysis.\n")
    print(f"Verified {audit['slice_preparation']['rows']} chrX markers. See {args.out / 'audit.json'}")


if __name__ == "__main__":
    main()
