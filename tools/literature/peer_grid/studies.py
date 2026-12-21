# SPDX-License-Identifier: GPL-3.0-or-later
"""Public evidence audit for six PEER factor-choice methods. No individual records."""
from pathlib import Path
import hashlib
import re
import urllib.request
import xml.etree.ElementTree as ET
import zlib

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
PAPERS = {
    "P019": ("PMC13600940", "981f032ea79a823e9dc9f85cab5e8dc8dd0735f9e5de9715cb0a46c0f6633fb8",
             49, ["5 to 50", "closest to 95%", "Benjamini", "0.05"]),
    "P104": ("PMC13649572", "069c1e7784693dbecc01711ccd1bca4d6d7ff4ab526e584b8e14cd48f88ece4c",
             39, ["ten to 98 in increments of four", "most genome-wide significant"]),
    "P183": ("PMC12824624", "034abc1017e16e690c326f296d26127bd0c8b1e233de50581545960895ec5c90",
             17, ["15 for n < 150", "30 for n ≥ 150", "45 for n ≥ 250", "60 for n ≥ 350"]),
    "P203": ("PMC11568756", "14d18d98780e63b9503392c9d625196138aecb62c4093d7160eb5f9075bdf22a",
             20, ["5, 10, 15, 20, 25, 30, 35, 40, 45, and 50", "minimum number", "maximized"]),
    "P212": ("PMC12614742", "8cc39245aa1424ee75ae680c319d80c8a48e7dc5481eb22bb7c486cc379978dd",
             11, ["0 to 100 by 10", "1 × 10−5", "<1%", "40 for GTEx and 20 for FUSION"]),
    "P219": ("PMC11393713", "72c46ce66655fd6d0cf6e76c3184e8ee3520033682d761e0a9557e497461f0d3",
             29, ["664 samples", "seven nominal-pass", "Benjamini-Hochberg", "30 PEER factors"]),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(refs, sources, name, url, expected):
    path = refs/name
    if not path.exists():
        with urllib.request.urlopen(url, timeout=120) as response:
            data = response.read()
        require(hashlib.sha256(data).hexdigest() == expected, url)
        path.write_bytes(data)
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == expected, name)
    sources[name] = dict(url=url, sha256=expected)
    return data


def measurements(pdf):
    # The pinned raster is a 2125 x 1417 RGB image. Count pixels in rolling
    # 17 by 17 neighborhoods to distinguish isolated markers from grid lines.
    marker = re.search(rb"/Width 2125/Height 1417/Type/XObject>>stream\r\n", pdf)
    require(marker, "Check Figure S4 image")
    raw = zlib.decompress(pdf[marker.end():])
    require(hashlib.sha256(raw).hexdigest() ==
            "0d70d33d4f9b77a8cf4770d6b86cd1f01310e9b90405cfd0a0b711cabd048cbd", "Figure S4 pixel digest")
    width = 2125
    red = raw[::3].translate(bytes(int(i < 150) for i in range(256)))
    vertical = [0]*width
    points = []
    for y in range(0,1303):
        base = y*width
        for x in range(222,2049):
            vertical[x] += red[base+x]
            if y >= 17:
                vertical[x] -= red[base+x-17*width]
        if y-8 <= 33:
            continue
        count = sum(vertical[222:239])
        for x in range(231,2040):
            count += vertical[x+8] - vertical[x-9]
            if count >= 280:
                points.append((x,y-8))
    groups = []
    for x,y in sorted(points):
        if not groups or x-groups[-1][-1][0] > 2:
            groups.append([])
        groups[-1].append((x,y))
    # Horizontal ticks 0..50. Vertical ticks 10,000..18,000 in 2,000 increments.
    coords = [(sum(x for x,y in g)/len(g), sum(y for x,y in g)/len(g)) for g in groups]
    results = [(round((x-258)/35.12),round(18267.5223-7.13393904*y)) for x,y in coords]
    require([k for k,n in results] == [0,1,2,3,4,5,10,15,20,25,30,35,40,45,50], "Check S4 points")
    require(all(abs(n-target) <= 10 for (_,n),target in zip(results,[
        9364,11897,12988,13681,14403,14786,15690,16119,16470,16747,17077,17297,17426,17518,17690])),
        "Check S4 graphical calibration")
    return results


def check(refs: Path, folder: Path):
    sources, evidence = {}, {}
    for key, (pmc, sha, i, anchors) in PAPERS.items():
        name = pmc+".1.xml"
        doc = ET.fromstring(source(refs, sources, name, PMC+pmc+".1/"+name, sha))
        ps = [" ".join("".join(p.itertext()).split()) for p in doc.find("body").iter("p")]
        require(all(a in ps[i-1] for a in anchors), key+" Methods")
        evidence[key] = dict(pmc=pmc, paragraph=i)
        if key == "P203":
            require("20 PEER factors" in ps[20] and "q values < 0.05" in ps[20], "P203")
            evidence[key].update(reported=20)
        if key == "P212":
            rows = [[("".join(td.itertext())).strip() for td in tr]
                    for tr in next(doc.iter("table-wrap")).iter("tr")][2:]
            counts = [[int(v.replace(",","")) for v in r[1:3]] for r in rows]
            require(counts == [[21866,10258],[21420,9309],[24071,12283]], "P212 Table 1")
            require(["FUSION" in rows[0][0], "GTEx" in rows[1][0]] == [True,True], "P212 order")
            evidence[key].update(table1=counts, reported={"FUSION":20,"GTEx":40},
                                 scope="Selected-run controls only. The full factor curves were unavailable.")
    pdf = source(refs, sources, "mmc1.pdf", PMC+"PMC11393713.1/mmc1.pdf",
                 "812bce683ff7e0018f68aeba89038a30c980d93facfa1ea2bac093e29400f1b0")
    curve = measurements(pdf)
    evidence["P219"].update(figure="S4", nominal_runs_in_methods=7, approximate_points=curve, reported=30,
                            scope="Raster estimates for visual comparison. No automatic choice from these points.")
    text = "group\tfactors\tdiscoveries\n"+"".join(f"S4_estimate\t{k}\t{n}\n" for k,n in curve)
    (folder/"p219.tsv").write_bytes(text.encode())
    return sources, evidence
