"""Intersect P078's public SNP position filters with the archived AADR v54.1 marker map."""
import argparse
import hashlib
import json
from pathlib import Path

CHR = range(1, 23)
AADR_SHA = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
NOTE_SHA = "f1a97fece2b94c90f591b3f39e932ac24d66c719d691818b9d8c20a01aa4f396"

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def make_grid(aadr, filters, notebook, output):
    assert digest(aadr)==AADR_SHA and digest(notebook)==NOTE_SHA
    ends = {}
    for cell in json.loads(notebook.read_bytes())["cells"]:
        for result in cell.get("outputs", []):
            text = "".join(result.get("text", []))
            if text.startswith("ch 1:"):
                for line in text.splitlines():
                    label, pair = line.split(": ")
                    ends[int(label.split()[1])] = list(map(float,pair.split(" - ")))
    assert set(ends)==set(CHR)
    sites = {}
    for ch in CHR:
        data = filters/f"snps_bcftools_ch{ch}.csv"
        sites[ch] = {}
        for line in data.read_text().splitlines():
            chrom, bp = map(int,line.split())
            assert chrom==ch and bp not in sites[ch]
            sites[ch][bp] = None
    with aadr.open() as f:
        for line in f:
            rs,ch,m,bp,ref,alt = line.split()
            bp, ch = int(bp),int(ch)
            if ch in sites and bp in sites[ch]:
                if sites[ch][bp] not in (None,m):
                    raise ValueError(f"Ambiguous marker map at {ch}:{bp}")
                sites[ch][bp] = m
    summary = {}
    with output.open("x", encoding="ascii",newline="\n") as f:
        f.write("chromosome\tmorgan\n")
        for ch, positions in sites.items():
            ordered = [positions[p] for p in sorted(positions)]
            if None in ordered or any(float(a)>float(b) for a,b in zip(ordered,ordered[1:])):
                raise ValueError(f"Incomplete or decreasing marker map on {ch}")
            for m in ordered:
                f.write(f"{ch}\t{m}\n")
            bounds = [float(ordered[0]),float(ordered[-1])]
            summary[ch] = {"positions":len(positions),"source_bounds":bounds,
                           "saved_h5_bounds_5_decimals":ends[ch],
                           "within_print_precision":[abs(x-y)<=0.00000501 for x,y in zip(bounds,ends[ch])]}
    return {"status":"public marker reconstruction","grid_sha256":digest(output),"aadr_sha256":AADR_SHA,
            "positions":sum(len(v) for v in sites.values()),"chromosomes":summary,
            "scope":"Published filter positions matched to AADR. Historical HDF5 marker interiors are unverified."}

if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("aadr","filters","notebook","out"):
        p.add_argument(arg,type=Path)
    a=p.parse_args()
    print(json.dumps(make_grid(a.aadr,a.filters,a.notebook,a.out), indent=2))
