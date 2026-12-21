# SPDX-License-Identifier: GPL-3.0-or-later
"""Original PLINK 1.07 comparison for P114's combined, per-region CNV exports."""
from collections import Counter
from hashlib import sha256
from io import BytesIO
import math
from pathlib import Path
import shutil
import subprocess
from urllib.request import urlopen
from zipfile import ZipFile

ARCHIVE = "https://zenodo.org/api/records/20802211/files/EAS_SCZ_rCNV_analysis.zip/content"
ARCHIVE_BYTES = 1867156
ARCHIVE_SHA256 = "4972138b4b934f6be9cee6c230f85e987407d28a483e035b452e78993ecf5783"
ROOT = "EAS_SCZ_rCNV_analysis-main/"
GENE = ROOT + "analysis_code/gene_focus_assoc/"
ANNOTATION = ROOT + "misc/gencode.v19.gene.annot.csv"
SUMMARY = GENE + "10_summary_frequency.py"
PINS = {
    ANNOTATION: "5e2cdee8fd20b47503b287b04e0cd64a07dd59daaf0b00a75cc48eb58107af32",
    SUMMARY: "1b6d9e0d7507cafccc3d5517ebc14dcf197ecb99030e5c7dabdd5ac8d536d4c5",
    GENE + "09_make_gene_cnv_matrix.r": "d5cf3f9ba5e4cb754efab99394082420786effd9d9fc95feaf4bfe5aeba466f5",
    GENE + "09_make_gene_cnv_matrix.sh": "26435f9bafaa72b89a92d1b2bc5c7e6558e09db2975949b26fc2a7195207cc86",
    ROOT + "calling_code/02_11_CNV_filtering_byPLINK.pl":
        "3daecdeaf661a77ad902531e699278622aa3cb95cfb35a9625bd3d6ec03c96aa",
    ROOT + "calling_code/03_1_cnvburden.r":
        "c87c41e8137a5417eec6e32c093beb3dd5a8bced207dc9a6abb55368f74e878f",
}
HEADER = "FID IID CHR BP1 BP2 TYPE SCORE SITES".split()


def author() -> ZipFile:
    """Read the pinned publication archive as data only. The caller closes the returned ZIP."""
    with urlopen(ARCHIVE, timeout=120) as response:
        data = response.read(ARCHIVE_BYTES + 1)
    if len(data) != ARCHIVE_BYTES or sha256(data).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("P114 Zenodo archive changed")
    archive = ZipFile(BytesIO(data))
    try:
        for member, expected in PINS.items():
            if sha256(archive.read(member)).hexdigest() != expected:
                raise ValueError(f"P114 archive member changed: {member}")
    except Exception:
        archive.close()
        raise
    return archive


def _fields(path, width):
    rows = [line.split() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not rows or any(len(row) != width for row in rows):
        raise ValueError(f"Expected nonempty {width}-column file: {path}")
    return rows


def _counts(path, region, events):
    # 10_summary_frequency.py reads the first block and renames precisely two copy numbers.
    # The original log counts retained segments, including repeated hits in one individual.
    lines = iter(path.read_text(encoding="utf-8", errors="replace").splitlines())
    if not any("CopyN Case/Control" in line for line in lines):
        raise ValueError(f"Missing PLINK binary phenotype counts for {region}")
    counts = []
    observed = {}
    for line in lines:
        if not line.strip():
            break
        number, case, separator, control = line.split()
        if separator != "/" or number in observed or not (case.isdigit() and control.isdigit()):
            raise ValueError(f"Invalid PLINK CopyN block for {region}")
        observed[number] = int(case) + int(control)
        label = {"1": "del", "3": "dup"}.get(number, number)
        counts.append([region + ".log", label, case, control])
    if not counts or observed != dict(Counter(row[5] for row in events)):
        raise ValueError(f"PLINK log and retained segments disagree for {region}")
    return counts


def original(plink: Path, folder: Path, cnv: Path, fam: Path, regions: Path,
             kind: str, kb: float, sites: int) -> dict:
    """Replay the staged export for small, nonempty test regions with prepared calls."""
    if kind not in ("all", "del", "dup") or not math.isfinite(kb) or kb < 0 or sites < 0:
        raise ValueError("Expected all/del/dup and nonnegative minimum kb and site counts")
    if _fields(cnv, 8)[0] != HEADER:
        raise ValueError("Unexpected PLINK CNV header")
    _fields(fam, 6)
    loci = _fields(regions, 4)
    if len({r[3] for r in loci}) != len(loci):
        raise ValueError("Each test region must have a unique ID")
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(cnv, folder / "calls.cnv")
    shutil.copyfile(fam, folder / "calls.fam")
    shutil.copyfile(regions, folder / "count.txt")

    def invoke(directory, *args):
        try:
            result = subprocess.run([plink, "--noweb", *args], cwd=directory, timeout=60,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f"PLINK timed out in {directory} after 60 seconds: {args}") from exc
        if result.returncode:
            msg = result.stdout[-800:].decode("utf-8", errors="replace")
            raise RuntimeError(f"PLINK exited {result.returncode} in {directory}: {args}\n{msg}")

    invoke(folder, "--cnv-list", "calls.cnv", "--cnv-make-map", "--out", "calls")
    filters = [] if kind == "all" else ["--cnv-" + kind]
    # The R loop uses Allfreq and an empty size argument even in the directory labelled 20kb.
    # Nonzero cutoffs exercise the earlier calling-stage filters on the prepared panel.
    if kb > 0:
        filters.extend(["--cnv-kb", str(kb)])
    if sites > 0:
        filters.extend(["--cnv-sites", str(sites)])

    reports = {}
    for index, locus in enumerate(loci):
        region = locus[3]
        directory = folder / f"region-{index}"
        directory.mkdir()
        (directory / "one.txt").write_text("\t".join(locus) + "\n", encoding="utf-8")
        prefix = "../calls"
        for stage in ("type_loop", "freq_loop", "size_loop"):
            options = [*filters, "--cnv-intersect", "one.txt"] if stage == "type_loop" else []
            invoke(directory, "--cfile", prefix, *options, "--cnv-write", "--out", stage)
            invoke(directory, "--cfile", stage, "--cnv-make-map", "--out", stage)
            prefix = stage
        # The final --cnv-write overwrites the log from the earlier track command.
        # Use a fixed basename on disk so an input ID never supplies a path.
        invoke(directory, "--cfile", prefix, "--cnv-freq-method2", "0.5", "--cnv-write-freq",
               "--cnv-write", "--cnv-count", "../count.txt", "--out", "export")
        header, *events = _fields(directory / "export.cnv", 9)
        if header != HEADER + ["FREQ"] or not events:
            raise ValueError(f"Unexpected or empty PLINK frequency export for {region}")
        reports[region] = {
            "counts": _counts(directory / "export.log", region, events),
            "events": events,
            "map": _fields(directory / "size_loop.cnv.map", 4),
        }
    return reports
