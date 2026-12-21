# SPDX-License-Identifier: GPL-3.0-or-later
"""Read the pinned PEER figure markers. Requires only the Python standard library."""
import hashlib
import io
from pathlib import Path
import re
import urllib.request
import zipfile
import zlib

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
FIG30 = "41586_2026_10836_MOESM4_ESM.zip"
FIG23 = "41588_2026_2733_MOESM1_ESM.pdf"
MEMBER = "2024-09-19723C-s4/FigS30.pdf"
PINS = {
    FIG30: (PMC + "PMC13600940.1/" + FIG30, "9cbaaa4333242add2718d6e4909f2d55e3a4c6d8c0556bbd728c74f150976fc9"),
    FIG23: (PMC + "PMC13649572.1/" + FIG23, "9bb3ea60c3d488b32ff3d34a4110272eefb96199f6103b6302c6fcf5cf948647"),
}
S30_MEMBER = "f8a659ac9aef1adf5ad5ef9eb4c5c5b630320db72bcbe95d0303b3dac3ee2ce3"
S23_STREAM = "c5ae9ba52ab06cf53ba00d34436b07bb3e7302cb542f6f132dc549fa7022bbf7"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load(refs, name):
    path = refs / name
    url, expected = PINS[name]
    if path.exists():
        data = path.read_bytes()
    else:
        with urllib.request.urlopen(url, timeout=180) as response:
            data = response.read()
        require(digest(data) == expected, f"Check the PMC version of {name}")
        with path.open("xb") as output:
            output.write(data)
    require(digest(data) == expected, f"Check the cached copy of {name}")
    return data


def stream(pdf, number):
    # Only the two exact releases above. Both use a direct Flate stream.
    pattern = rb"(?:^|[\r\n])%d 0 obj\b(.*?)\bstream(?:\r\n|\r|\n)" % number
    matches = list(re.finditer(pattern, pdf, re.S))
    require(len(matches) == 1 and b"FlateDecode" in matches[0][1], "Check the figure object")
    return zlib.decompress(pdf[matches[0].end():])


def point(x, y, tolerance):
    require(abs(x-round(x)) < 0.01 and abs(y-round(y)) < tolerance, "Ambiguous figure coordinate")
    return round(x), round(y)


def facs_mg(archive):
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        pdf = z.read(MEMBER)
    require(digest(pdf) == S30_MEMBER, "Check Supplementary Fig. 30 member")
    data = stream(pdf, 9)
    require(digest(data) == "464bb5560163beac88a99c1b5b5101cae6316a826cfb2a9cc283e3e0bb1f40bd", "Check S30 drawing commands")
    # The three sets of filled circle markers precede the polylines and the legend.
    plot = data.split(b"0.5 w 0 J", 1)[0]
    marker = rb"q 1 0 0 1 ([\d.]+) ([\d.]+) cm\s+0 0 m\s+0 0\.(?:645|639) "
    xy = re.findall(marker, plot)
    require(len(xy) == 69, "Expected 23 markers for each FACS-MG method")
    require(all(s in data for s in (b"rePEER", b"PEER + PC1:3", b"(PEER)")), "Check legend")
    full = {}
    for i, group in enumerate(("rePEER", "PEER_PC1to3", "PEER")):
        # x ticks at 0 and 60. Markers start at their left edge, radius about 1.17.
        # y ticks at 600 and 1800. Use unrounded coordinates until the final integer.
        values = [point((float(x)+1.17-33.8445)*60/(145.0783-33.8445),
                        600+(float(y)-25.7441)*1200/(232.5731-25.7441), 0.025)
                  for x, y in xy[i*23:(i+1)*23]]
        require([k for k, _ in values] == [*range(1, 11), *range(15, 76, 5)], "Check S30 grid")
        full[group] = values
    grid = {g: [(k, n) for k, n in values if 5 <= k <= 50] for g, values in full.items()}
    selected = {}
    for group, values in grid.items():
        peak = max(n for k, n in values)
        distances = [(abs(20*n - 19*peak), k) for k, n in values]
        best, second = sorted(distances)[:2]
        require(best[0] < second[0], "Ambiguous S30 closest-to-95% control")
        selected[group] = best[1]
    require(selected == {"rePEER": 30, "PEER_PC1to3": 35, "PEER": 40}, "Check S30 coordinates")
    return full, grid, selected


def psychad(pdf):
    # PDF page 24, form XObject /Fm693. The 184 filled data symbols are followed
    # by eight colored legend markers and then eight outlined selection circles.
    data = stream(pdf, 1864)
    require(digest(data) == S23_STREAM, "Check Supplementary Fig. 23 drawing commands")
    text = " ".join(data.decode("latin1").split())
    marks = list(re.finditer(r"cm ([\d.]+) (-?[\d.]+) m (?:[^c]* c ){4}([BS]) Q", text))
    require("".join(m[3] for m in marks) == "B"*192 + "S"*8, "Check S23 symbols")

    def color(m):
        return re.findall(r"([\d.]+ [\d.]+ [\d.]+) SC ", text[:m.start()])[-1]

    labels = ("Astro", "EN", "Endo", "Immune", "IN", "Mural", "Oligo", "OPC")
    groups = dict(zip(map(color, marks[184:192]), labels))
    require(len(groups) == 8, "Check S23 legend colors")

    def decode(m):
        # Recover marker centers in local coordinates. y increases downward in
        # the axis layer, unlike the data layer. Ticks span 25..100 and 0..10k.
        # Outlined circles differ slightly from filled marker centers. Require
        # agreement with the observed marker and maximum below as well.
        radius = 4.604 if m[3] == "S" else 1.937
        tolerance = 0.4 if m[3] == "S" else 0.25
        return point(25+(float(m[1])+radius-119.918)*75/(419.004-119.918),
                     (378.525+float(m[2]))*10000/(378.525-8.382), tolerance)

    full = {g: [] for g in labels}
    for m in marks[:184]:
        full[groups[color(m)]].append(decode(m))
    circled = {groups[color(m)]: decode(m) for m in marks[192:]}
    require(circled == {"Astro": (94, 6486), "EN": (98, 9718), "Endo": (34, 260),
                        "Immune": (70, 2931), "IN": (98, 7362), "Mural": (50, 459),
                        "Oligo": (94, 7469), "OPC": (94, 4092)}, "Check S23 selection circles")
    grid = list(range(10, 99, 4))
    for group, values in full.items():
        expected = [34 if group == "Endo" and k == 38 else k for k in grid]
        require([k for k, n in values] == expected, f"Unexpected {group} grid")
        require(circled[group] == max(values, key=lambda v: (v[1], -v[0])), f"Check {group} maximum")
    require(full["Endo"].count((34, 260)) == 2, "Check repeated Endo marker")
    complete = {g: v for g, v in full.items() if g != "Endo"}
    return full, complete, circled


def write_grid(path, series):
    lines = ["group\tfactors\tdiscoveries"]
    for group, values in series.items():
        lines.extend(f"{group}\t{k}\t{n}" for k, n in values)
    data = ("\n".join(lines)+"\n").encode()
    if path.exists():
        require(path.read_bytes() == data, f"Choose a fresh output folder for {path.name}")
    else:
        with path.open("xb") as stream_out:
            stream_out.write(data)


def prepare(refs: Path, folder: Path):
    """Return pinned source identities and controls for the two paper-specific grids."""
    refs.mkdir(parents=True, exist_ok=True)
    sources = {name: {"url": url, "sha256": sha} for name, (url, sha) in PINS.items()}
    original, restricted, closest = facs_mg(load(refs, FIG30))
    full, complete, circled = psychad(load(refs, FIG23))
    folder.mkdir(parents=True, exist_ok=True)
    write_grid(folder / "p019.tsv", restricted)
    write_grid(folder / "p104.tsv", complete)
    write_grid(folder / "endo.tsv", {"Endo": full["Endo"]})
    return sources, {
        "p019": closest,
        "p104": {g: circled[g][0] for g in complete},
        "p019_grid": ",".join(str(k) for k, n in restricted["rePEER"]),
        "p019_raw": {g: [list(v) for v in rows] for g, rows in original.items()},
        "p104_raw": {g: [list(v) for v in rows] for g, rows in full.items()},
        "p104_circles": {g: list(v) for g, v in circled.items()},
        "p019_member": MEMBER,
        "p019_member_sha256": S30_MEMBER,
        "p104_stream_sha256": S23_STREAM,
        "p019_scope": "FACS-MG Fig. S30 compares three methods over 1 through 75 factors. "
                      "PEER_PC1to3 includes genotype PCs 1 to 3. rePEER uses the second round. "
                      "We apply the article's closest-to-95% criterion only to plotted points in "
                      "the Methods range 5 through 50. The selections are derived, not labeled in S30.",
        "p104_scope": "S23 counts detected eGenes. Astro and Oligo each tie at 94 and 98 factors. "
                      "Both circles identify 94. Endo shows 34 twice and lacks 38. Keep both points "
                      "and exclude Endo from the complete-grid comparison. Counts in the figure "
                      "differ from final study-wide eGene totals.",
        "limits": "Pairs give factor count and discovery count reconstructed from vector positions "
                  "rounded to nearest integers. These controls check selection only. They do not "
                  "repeat PEER fitting, eQTL discovery or multiple-testing correction.",
    }
