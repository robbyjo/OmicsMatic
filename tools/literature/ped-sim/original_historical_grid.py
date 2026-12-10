#!/usr/bin/env python3
"""Rebuild the P078 genetic coordinate grid from the authors' public HDF-derived site exports."""
import argparse
import csv
import hashlib
import io
import json
import re
import zipfile
from contextlib import nullcontext
from pathlib import Path

ZIP_SHA = "877f6e5c30f528e870b9c164a0782a3db9ad9430b8af8ceb1aa1015a89e44a9b"
AADR_SHA = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
NOTEBOOK_SHA = "f1a97fece2b94c90f591b3f39e932ac24d66c719d691818b9d8c20a01aa4f396"
CHROMOSOMES = range(1,23)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_sources(source, existing):
    rows, identities = {}, {}
    if source.is_dir():
        if not existing:
            raise ValueError("Supply --verified-receipt when restoring individual AF TSVs")
        expected = {x["member"]:x["sha256"] for x in json.loads(existing.read_text())["chromosomes"].values()}
        collection = nullcontext()
    else:
        if digest(source) != ZIP_SHA:
            raise ValueError("Wrong public vignette ZIP")
        expected = {}
        collection = zipfile.ZipFile(source)
    with collection as archive:
        for ch in CHROMOSOMES:
            member = f"data/afs/v51.1_1240k_AF_ch{ch}.tsv"
            data = archive.read(member) if archive else (source/member).read_bytes()
            sha = hashlib.sha256(data).hexdigest()
            if expected and sha != expected[member]:
                raise ValueError(f"Upstream member identity mismatch: {member}")
            positions = []
            for row in csv.DictReader(io.StringIO(data.decode()),delimiter="\t"):
                bp=int(row["pos"])
                if int(row["ch"])!=ch or (positions and positions[-1]>bp):
                    raise ValueError(f"Unexpected chromosome or position ordering: {member}")
                positions.append(bp)
            if not positions:raise ValueError("Empty site list: "+member)
            rows[ch]=positions
            identities[ch]=dict(member=member,bytes=len(data),sha256=sha,positions=len(positions),
                                first_bp=positions[0],last_bp=positions[-1],
                                duplicate_occurrences=len(positions)-len(set(positions)))
    return rows, identities


def make_grid(aadr, source, notebook, output, existing=None):
    if digest(aadr)!=AADR_SHA or digest(notebook)!=NOTEBOOK_SHA:
        raise ValueError("Wrong AADR version or saved notebook")
    expected={}
    for cell in json.loads(notebook.read_bytes())["cells"]:
        for result in cell.get("outputs",[]):
            text="".join(result.get("text",[]))
            if text.startswith("ch 1:"):
                for ch,a,b in re.findall(r"^ch (\d+): (-?[\d.]+) - (-?[\d.]+)",text,re.M):
                    expected[int(ch)]=(float(a),float(b))
    if set(expected)!=set(CHROMOSOMES):raise ValueError("Incomplete saved endpoints")
    sites,identity=read_sources(source,existing)
    coordinates={ch:dict.fromkeys(positions) for ch,positions in sites.items()}
    with aadr.open() as handle:
        for row in handle:
            _,ch,morgan,pos,_,_=row.split()
            if ch.isdigit() and int(ch) in sites and int(pos) in coordinates[int(ch)]:
                refs=coordinates[int(ch)]
                if refs[int(pos)] is not None and refs[int(pos)]!=morgan:
                    raise ValueError("Conflicting AADR map values at an exported site")
                refs[int(pos)]=morgan
    for ch in CHROMOSOMES:
        values=[coordinates[ch][pos] for pos in sites[ch]]
        if None in values or any(float(a)>float(b) for a,b in zip(values,values[1:])):
            raise ValueError(f"Missing or unordered map values on chromosome {ch}")
        endpoints=[float(values[0]),float(values[-1])]
        matches=[abs(a-b)<=.00000501 for a,b in zip(endpoints,expected[ch])]
        identity[ch].update(reconstructed_endpoints_M=endpoints,saved_endpoints_M=expected[ch],
                            within_saved_precision=matches)
        if not all(matches):raise ValueError(f"Saved chromosome {ch} bounds disagree")
    with output.open("x",encoding="ascii",newline="\n") as handle:
        handle.write("chromosome\tmorgan\n")
        for ch in CHROMOSOMES:
            for pos in sites[ch]:handle.write(f"{ch}\t{coordinates[ch][pos]}\n")
    return dict(marker_source="v51.1 HDF-derived AF table site positions in author's original order",
                map_source="AADR v54.1 public marker coordinates",archive_sha256=ZIP_SHA,aadr_sha256=AADR_SHA,
                process_notebook_sha256=NOTEBOOK_SHA,grid_sha256=digest(output),grid_bytes=output.stat().st_size,
                rows=sum(len(x) for x in sites.values()),saved_endpoints_within_precision=44,
                duplicate_position_occurrences_retained=sum(x["duplicate_occurrences"] for x in identity.values()),
                site_check_chr21={"phase3_sites_only_url":"https://1000genomes.s3.amazonaws.com/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz",
                                  "requested_first_bp":10205629,"requested_first_morgan":-0.008529,
                                  "first_hdf_export_bp":14601415,"first_hdf_export_morgan":0.00861,
                                  "both_sites_phase3_pass_biallelic":True},
                scope="The deposited site exports are from v51.1; the saved v54.1 HDF interior is not independently deposited.",
                chromosomes=identity)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("aadr","source","notebook","output","receipt"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--verified-receipt",type=Path)
    a=p.parse_args()
    result=make_grid(a.aadr,a.source,a.notebook,a.output,a.verified_receipt)
    with a.receipt.open("x") as out:json.dump(result,out,indent=2);out.write("\n")
