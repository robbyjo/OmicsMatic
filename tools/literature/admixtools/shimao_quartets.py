"""Prepare the Miaoliang rows of Shimao Table S10A/B from OMIX and the AADR v62 1240K Mbuti panel."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

BOOK = "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"


def select(book, individuals):
    if hashlib.sha256(book.read_bytes()).hexdigest() != BOOK:
        raise ValueError("Unexpected Shimao workbook")
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    metadata = {r[2]: r[3] for r in list(wb["S1.Sample info."].values)[2:] if r[2] and r[3]}
    if len(individuals) != 207 or {r[0] for r in individuals} != set(metadata):
        raise ValueError("Table S1 and deposited individual IDs differ")
    rows = list(wb["S10.Dstat_west_o"].values)
    wb.close()
    present = set(metadata.values())
    tests = []
    for title, anchor in [(2, "Zhoujiazhuang3"), (48, "Shimao_HJGD3")]:
        header, data = rows[title + 1], rows[title + 2]
        if anchor not in rows[title - 1][1] or data[0] != "Miaoliang" or header[0] != "X/Y":
            raise ValueError("Unexpected Table S10 heading")
        for col, (y, z) in enumerate(zip(header, data), 1):
            if y in present and y not in (anchor, "Miaoliang") and isinstance(z, (float, int)):
                tests.append({"workbook_row": title + 3, "workbook_col":col,
                              "groups":["Mbuti", y, anchor, "Miaoliang"], "published_z":z})
    if not tests or len({tuple(t["groups"]) for t in tests}) != len(tests):
        raise ValueError("Empty or repeated study quartets")
    return tests, metadata


def prepare(omix, book, panel, dest):
    dest.mkdir(parents=True, exist_ok=False)
    individuals = [r.split() for r in (omix / "OMIX007494-05.ind").read_text().splitlines() if r.strip()]
    tests, metadata = select(book, individuals)
    groups = {g for t in tests for g in t["groups"]}
    selected = [(i, (r[0], r[1], metadata[r[0]])) for i,r in enumerate(individuals) if metadata[r[0]] in groups]
    fam = [r.split() for r in panel.with_suffix(".fam").read_text().splitlines() if r.strip()]
    outgroup = [(i, (r[1], {"1":"M","2":"F"}.get(r[4],"U"), "Mbuti"))
                for i,r in enumerate(fam) if r[0] == "Mbuti.DG"]
    if len(outgroup) != 14:
        raise ValueError("Expected the 14 release-labelled Mbuti.DG individuals")
    if any("kinship" in r[0] or "identical_twins" in r[0] for _,r in selected):
        raise ValueError("Table S1 subgroup includes a separately flagged individual")
    assignments = [r for _,r in selected + outgroup]
    (dest / "study.ind").write_text("".join(" ".join(r) + "\n" for r in assignments))
    # The paper names Mbuti without an individual list. Repeat with the
    # three SGDP calls in the same release, keeping study samples fixed.
    sgdp = {f"S_Mbuti-{n}.DG" for n in (1,2,3)}
    if {r[0] for _,r in outgroup if r[0] in sgdp} != sgdp:
        raise ValueError("SGDP Mbuti individuals are missing")
    with (dest / "sgdp.ind").open("x") as keep:
        for sample, sex, group in assignments:
            if group == "Mbuti" and sample not in sgdp:
                group = "Ignore"
            keep.write(f"{sample} {sex} {group}\n")
    if len({r[0] for r in assignments}) != len(assignments):
        raise ValueError("Repeated individual ID")
    (dest / "quartets.txt").write_text("".join(" ".join(t["groups"]) + "\n" for t in tests))
    # Both releases use the same 1,233,013 marker list. Validate ID, order, hg19
    # coordinate and both alleles on every row before decoding the PLINK calls.
    stride = (len(fam) + 3) // 4
    n = 1233013
    bedpath = panel.with_suffix(".bed")
    with bedpath.open("rb") as original:
        bed_header = original.read(3)
    if bedpath.stat().st_size != 3+n*stride or bed_header != bytes([108,27,1]):
        raise ValueError("Invalid variant-major PLINK panel")
    bed = np.memmap(bedpath,mode="r",dtype=np.uint8,offset=3,shape=(n,stride))
    rawpath = omix / "OMIX007494-01.geno"
    if rawpath.stat().st_size != n*(1+len(individuals)):
        raise ValueError("Invalid OMIX row width or count")
    raw = np.memmap(rawpath,mode="r",dtype=np.uint8,shape=(n,len(individuals)+1))
    oi = np.array([i for i,_ in outgroup])
    study_i = [i for i,_ in selected]
    # PLINK bits 00=A1/A1, 01=missing, 10=heterozygous, 11=A2/A2.
    coding = np.array([2,9,1,0],dtype=np.uint8)
    reversed_rows = 0
    with panel.with_suffix(".bim").open("rb") as ref, (omix / "OMIX007494-03.snp").open("rb") as snp, (dest / "study.geno").open("xb") as out:
        for offset in range(0,n,8192):
            end = min(n,offset+8192)
            switch = np.zeros(end-offset,dtype=bool)
            for j in range(end-offset):
                a, b = next(snp).split(), next(ref).split()
                if (a[0],a[1],a[3]) != (b[1],b[0],b[3]):
                    raise ValueError(f"Marker mismatch at row {offset+j+1}: {a[:4]} {b[:4]}")
                if a[4:6] != b[4:6]:
                    if a[4:6] != b[4:6][::-1]:
                        raise ValueError(f"Incompatible alleles on {a[0]}")
                    switch[j] = True
            reversed_rows += int(switch.sum())
            p = coding[(bed[offset:end,oi//4] >> (2*(oi%4))) & 3]
            p = np.where(switch[:,None] & (p != 9), 2-p,p)
            g = raw[offset:end,study_i]
            if np.any(raw[offset:end,-1] != 10) or not np.isin(g,[48,49,50,57]).all():
                raise ValueError("Malformed OMIX genotype")
            matrix = np.empty((end-offset, len(assignments)+1),dtype=np.uint8)
            matrix[:,:len(study_i)] = g
            matrix[:,len(study_i):-1] = p+48
            matrix[:,-1] = 10
            out.write(matrix.tobytes())
        if ref.readline() or snp.readline():
            raise ValueError("Excess marker rows")
    selection = {"study":"P071", "workbook_sha256":BOOK, "source_individuals":len(individuals),
                 "source_markers":n, "reversed_allele_rows":reversed_rows, "study_group_counts":dict(Counter(r[2] for r in assignments)),
                 "outgroup_source_label":"Mbuti.DG", "comparisons":tests}
    (dest / "selection.json").write_text(json.dumps(selection,indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["omix","book","panel","out"]:
        p.add_argument("--"+flag,type=Path,required=True)
    a = p.parse_args()
    prepare(a.omix,a.book,a.panel,a.out)
