# SPDX-License-Identifier: GPL-3.0-or-later
"""Select complete, in-range plot examples from the pinned Circos distribution."""
import csv
from hashlib import sha256
from io import BytesIO
from math import isfinite
from pathlib import Path
import tarfile

_ARCHIVE = "circos-src.tar"
_SHA256 = "a4203ffd2659188fb65f977764f3ece9868f7e304a2696fe4eb1f7c3f8dde07e"
_PREFIX = "circos-0.69-9/"
_HUMAN = _PREFIX + "data/karyotype/karyotype.human.txt"
_MOUSE = _PREFIX + "data/karyotype/karyotype.mouse.txt"
_LINKS = _PREFIX + "example/data/mm.bundle.txt"
_VALUES = _PREFIX + "example/data/heatmap.hs.mm.10e6.txt"


def _read(source):
    data = (source / _ARCHIVE).read_bytes()
    if sha256(data).hexdigest() != _SHA256:
        raise ValueError(f"Restore the original Circos 0.69-9 xz archive with SHA-256 {_SHA256}")
    members = {}
    wanted = {_HUMAN, _MOUSE, _LINKS, _VALUES}
    with tarfile.open(fileobj=BytesIO(data), mode="r|xz") as archive:
        for member in archive:
            if member.name in wanted:
                if not member.isfile() or member.name in members:
                    raise ValueError(f"Unexpected archive member {member.name}")
                members[member.name] = archive.extractfile(member).read()
    if members.keys() != wanted:
        raise ValueError("Missing Circos example files")
    meta = dict(distribution="Circos 0.69-9", file=_ARCHIVE, bytes=len(data), sha256=_SHA256,
                members={name: dict(bytes=len(raw), sha256=sha256(raw).hexdigest())
                         for name, raw in members.items()})
    return members, meta


def _inside(bounds, sector, begin, end):
    low, high = bounds[sector]
    return low <= int(begin) <= int(end) <= high


def _tsv(path, header, rows):
    with path.open("w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def prepare(source: Path, output_dir: Path):
    """Write original-format plot inputs and independent TSV projections into an existing directory."""
    members, meta = _read(source)
    karyotype = members[_HUMAN] + members[_MOUSE]
    bounds, bands = {}, []
    for line in karyotype.decode("ascii").splitlines():
        kind, parent, name, _, start, end, _ = line.split()
        if kind == "chr" and name not in bounds and int(start) < int(end):
            bounds[name] = (int(start), int(end))
        elif kind == "band":
            bands.append((parent, start, end))
        else:
            raise ValueError(f"Invalid karyotype entry {line}")
    if not all(_inside(bounds, *band) for band in bands):
        raise ValueError("Karyotype band outside its sector")

    # Preserve each pair of legacy lines, including styling. Never retain a lone endpoint.
    lines = members[_LINKS].splitlines(keepends=True)
    if len(lines) % 2:
        raise ValueError("Unpaired Circos link endpoint")
    links, link_text, dropped_links, seen = [], [], [], set()
    for i in range(0, len(lines), 2):
        a, b = [line.decode("ascii").split() for line in lines[i:i + 2]]
        if len(a) not in (4, 5) or len(b) not in (4, 5) or a[0] != b[0] or a[0] in seen:
            raise ValueError(f"Invalid Circos link pair at line {i + 1}")
        seen.add(a[0])
        if not (_inside(bounds, *a[1:4]) and _inside(bounds, *b[1:4])):
            dropped_links.append(a[0])
            continue
        links.append((a[0], *a[1:4], *b[1:4]))
        link_text.extend(lines[i:i + 2])

    bins = members[_VALUES].splitlines(keepends=True)
    values, value_text, dropped_bins = [], [], []
    for i, raw in enumerate(bins, 1):
        sector, start, end, value = raw.decode("ascii").split()
        if not isfinite(float(value)):
            raise ValueError(f"Nonfinite histogram value at line {i}")
        if not _inside(bounds, sector, start, end):
            dropped_bins.append(dict(line=i, sector=sector, start=int(start), end=int(end)))
            continue
        values.append(("value", sector, start, end, value))
        value_text.append(raw)

    if (len(bounds), len(bands), len(links), len(values)) != (45, 1265, 211, 271):
        raise ValueError("Unexpected Circos example row counts")
    (output_dir / "karyotype.txt").write_bytes(karyotype)
    (output_dir / "circos.txt").write_bytes(b"".join(link_text))
    (output_dir / "values.txt").write_bytes(b"".join(value_text))
    _tsv(output_dir / "karyotype.tsv", "sector start end",
         ((name, low, high) for name, (low, high) in bounds.items()))
    _tsv(output_dir / "circos.tsv", "id source start1 end1 target start2 end2", links)
    _tsv(output_dir / "values.tsv", "track sector start end value", values)

    return dict(meta, sectors=len(bounds), bands=len(bands),
                input_links=len(lines) // 2, links=len(links), excluded_links=len(dropped_links),
                input_values=len(bins), values=len(values), excluded_values=len(dropped_bins),
                exclusions=dict(link_ids=dropped_links, bins=dropped_bins),
                notes=[
                    "Original Circos plot examples, with human sectors followed by mouse sectors. "
                    "The combined karyotype retains all 1,265 bands. The sector TSV contains bounds only.",
                    "Only complete intervals within the supplied inclusive sector bounds are kept. "
                    "Original coordinates, row order and numeric text are preserved without clipping.",
                    "WARNING — 1 of 212 links was excluded. The mm1 endpoint of link91087bundle ends "
                    "at 197068432, beyond 195471971. Both endpoint lines were omitted.",
                    "WARNING — 22 of 293 histogram bins were excluded. The last bin on each of the "
                    "22 human autosomes exceeds the corresponding sector end.",
                ])
