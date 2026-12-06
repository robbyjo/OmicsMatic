"""Prepare the ten original 1240k capture libraries for a four-specimen P025 comparison."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time
import urllib.request
from xml.etree import ElementTree as ET

import openpyxl


TARGETS = ["RNI004", "RNI006", "RNI012", "RNI087"]
RUNS = {"ERR13475394", "ERR13475395", "ERR13475403", "ERR13475418", "ERR13475396", "ERR13475397",
        "ERR13475414", "ERR13475398", "ERR13475399", "ERR13475417"}
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB78725&result=read_run&fields="
       "run_accession,sample_alias,library_strategy,submitted_ftp,submitted_bytes,bam_ftp,fastq_bytes&format=json")
PANEL_SHA = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"


def fetch(url, timeout=180):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response:
                return response.read()
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def command(*args):
    return subprocess.check_output([str(s) for s in args], text=True)


def run(args):
    base = args.out
    base.mkdir(parents=True, exist_ok=True)
    libraries = base / "libraries"
    merged = base / "bams"
    libraries.mkdir(exist_ok=True)
    merged.mkdir(exist_ok=True)
    manifest = json.loads(args.ena_manifest.read_bytes() if args.ena_manifest else fetch(ENA))
    selection = []
    for r in manifest:
        name = r["sample_alias"][:6]
        if name not in TARGETS or r["library_strategy"] != "Targeted-Capture":
            continue
        for uri, size in zip(r["submitted_ftp"].split(";"), r["submitted_bytes"].split(";")):
            if ".TF.ontarget." in uri and uri.endswith(".bam"):
                selection.append((r["run_accession"], name, "https://" + uri, int(size)))
    assert {r[0] for r in selection} == RUNS and len(selection) == 10
    def get(row):
        accession, sample, url, size = row
        filename = url.rsplit("/", 1)[1]
        xml = ET.fromstring(fetch("https://www.ebi.ac.uk/ena/browser/api/xml/" + accession))
        listed, = [f for f in xml.findall(".//FILE") if f.get("filename", "").endswith("/" + filename)]
        assert listed.get("checksum_method") == "MD5"
        file = libraries / filename
        if not file.exists():
            content = fetch(url)
            assert len(content) == size and hashlib.md5(content).hexdigest() == listed.get("checksum"), accession
            with file.open("xb") as out:
                out.write(content)
        b = file.read_bytes()
        assert len(b) == size and hashlib.md5(b).hexdigest() == listed.get("checksum"), file
        command("samtools", "quickcheck", file)
        return {"run": accession, "specimen": sample, "file": str(file), "source": url, "bytes": size,
                "md5": listed.get("checksum"), "sha256": hashlib.sha256(b).hexdigest()}
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = sorted(pool.map(get, selection), key=lambda v: v["run"])

    for sample in TARGETS:
        inputs = [row["file"] for row in rows if row["specimen"] == sample]
        bam = merged / (sample + ".bam")
        if not bam.is_file():
            pending = merged / (sample + ".pending.bam")
            command("samtools", "merge", "-f", "-@", "2", pending, *inputs)
            hdr = command("samtools", "view", "-H", pending)
            require_chrom = re.findall(r"^@SQ\s+SN:([^\s]+)", hdr, re.M)
            assert all(str(i) in require_chrom for i in range(1, 23)), "Review BAM chromosome names before use."
            command("samtools", "quickcheck", pending)
            pending.replace(bam)
        command("samtools", "index", bam)
    sites = args.panel.read_bytes()
    assert hashlib.sha256(sites).hexdigest() == PANEL_SHA
    chromosome_rows = Counter()
    seen = set()
    outbed = base / "sites.bed"
    with outbed.open("w", encoding="ascii") as dst:
        for row in sites.decode("ascii").splitlines():
            _, chrom, _, pos, ref, alt = row.split()
            if not (chrom.isdigit() and 1 <= int(chrom) <= 22 and ref in ("A","C","G","T") and alt in ("A","C","G","T")):
                continue
            key = int(chrom), int(pos)
            assert key not in seen and ref != alt, "Review duplicate or multiallelic marker"
            seen.add(key)
            chromosome_rows[int(chrom)] += 1
            dst.write(f"{chrom}\t{int(pos)-1}\t{pos}\t{ref}\t{alt}\n")
    workbook = openpyxl.load_workbook(args.library_table, read_only=True, data_only=True)
    source_libraries = {}
    for r in workbook.worksheets[2].values:
        if not r or r[0] not in TARGETS:
            continue
        specimen, core, other = r[0],r[2],r[3]
        if other == "NA":
            if not core.startswith("Lib."):
                raise ValueError("Unrecognized CoreDB identifier in Supplementary Table S1.3.")
            name = core
        else:
            name = other
        if name in source_libraries:
            raise ValueError("Ambiguous library identifier in Supplementary Table S1.3.")
        source_libraries[name] = specimen
    observed_libraries = {Path(r["file"]).name.split(".TF.")[0]:r["specimen"] for r in rows}
    if observed_libraries != source_libraries or len(source_libraries) != 10:
        raise ValueError("Deposited capture libraries differ from Supplementary Table S1.3.")
    reported = {int(r[0]):int(r[1]) for r in workbook.worksheets[6].values if isinstance(r[0], (int,float)) and 1 <= r[0] <= 22}
    assert len(reported) == 22 and sum(reported.values()) == 1150639
    if dict(chromosome_rows) != reported:
        raise ValueError("The comparison SNP panel differs from the published chromosome totals.")
    (base / "targets.txt").write_text("\n".join(TARGETS) + "\n")
    result = {"ENA": ENA, "samples": TARGETS, "runs": rows, "panel_sha256": PANEL_SHA,
              "bed_sha256": hashlib.sha256(outbed.read_bytes()).hexdigest(), "bed_chromosome_counts": dict(chromosome_rows),
              "published_chromosome_counts": reported, "all_22_counts_equal": dict(chromosome_rows) == reported,
              "scope": "All 1240k capture libraries for the selected four specimens. Whole-genome and other capture assays are excluded."}
    (base / "preparation.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("out", "panel", "library-table"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--ena-manifest", type=Path)
    run(p.parse_args())
