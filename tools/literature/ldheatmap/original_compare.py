"""Compare packaged native and original operations to direct R on two released HapMap examples."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

SOURCE_COMMIT = "d65416cb9839252cd8bdcc72e47d465d7736e755"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def grid(path):
    with path.open(newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    names = rows[0][1:]
    if [r[0] for r in rows[1:]] != names or any(len(row) != len(names)+1 for row in rows):
        raise ValueError(f"Invalid labeled square matrix in {path}")
    return names, [r[1:] for r in rows[1:]]


def raster(pdf):
    import pypdfium2 as pdfium
    doc = pdfium.PdfDocument(str(pdf))
    try:
        if len(doc) != 1:
            raise ValueError("Original output must have exactly one page")
        page = doc[0]
        image = page.render(scale=1)
        try:
            return (image.width, image.height, image.stride, hashlib.sha256(bytes(image.buffer)).hexdigest())
        finally:
            image.close()
            page.close()
    finally:
        doc.close()


def profile(root, jar, pop, measure, library, rscript):
    folder = root / "comparison" / (pop+"-"+measure)
    folder.mkdir()
    g = root / "hapmap" / (pop+"-genotypes.tsv")
    pos = root / "hapmap" / (pop+"-positions.tsv")
    for mode in ["original","genotypes"]:
        flags = ["--rscript",str(rscript),"--library",str(library)] if mode == "original" else []
        result = folder/mode
        with (folder/(mode+".log")).open("xb") as log:
            subprocess.run(["java","-Xmx1g","-jar",str(jar),"ldheatmap",mode,"--genotypes",str(g),
                            "--positions",str(pos),"--measure",measure,"--out",str(result),*flags],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
    reference = root / "direct"
    stem = pop+"-"+measure
    names, exact = grid(reference / (stem+"-matrix.tsv"))
    color_names, colors = grid(reference / (stem+"-colors.tsv"))
    r_names, original = grid(folder/"original"/"matrix.tsv")
    j_names, native = grid(folder/"genotypes"/"ld.tsv")
    fill_names, fills = grid(folder/"original"/"cell-colors.tsv")
    if any(labels != names for labels in [color_names,r_names,j_names,fill_names]):
        raise ValueError("Marker identities or map order differ")
    node = ET.parse(folder/"genotypes"/"heatmap.svg").getroot()
    rects = {(int(x.attrib["data-i"])-1,int(x.attrib["data-j"])-1):x.attrib["fill"].upper()
             for x in node.iter() if "data-i" in x.attrib}
    pairs = len(names)*(len(names)-1)//2
    if len(rects) != pairs:
        raise ValueError("SVG tile count differs")
    native_max = original_max = 0.0
    native_fills = original_fills = lower = 0
    for i in range(len(names)):
        for j in range(len(names)):
            if i >= j:
                if {exact[i][j],original[i][j],native[i][j],colors[i][j],fills[i][j]} != {"NA"}:
                    raise ValueError("Nonempty diagonal or lower triangle")
                lower += 1
                continue
            v = float(exact[i][j])
            diff = [abs(v-float(a[i][j])) for a in [original,native]]
            if not all(map(math.isfinite,diff)):
                raise ValueError("Nonfinite genotype comparison")
            original_max = max(original_max,diff[0])
            native_max = max(native_max,diff[1])
            native_fills += rects[i,j] == colors[i][j].upper()
            original_fills += fills[i][j].upper() == colors[i][j].upper()
    pixel = raster(reference/(stem+".pdf")) == raster(folder/"original"/"heatmap.pdf")
    return dict(population=pop,measure=measure,markers=len(names),pairs=pairs,lower_and_diagonal_empty=lower,
                maximum_original_error=original_max,maximum_native_error=native_max,
                matching_original_fills=original_fills,matching_native_svg_fills=native_fills,
                original_pdf_identical_72dpi_raster=pixel,
                passed=original_max <= 1e-11 and native_max <= 1e-9 and pairs==native_fills==original_fills and pixel)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["root","jar","library","rscript"]:
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    root=a.root.resolve()
    (root/"comparison").mkdir()
    rows=[profile(root,a.jar.resolve(),pop,m,a.library.resolve(),a.rscript.resolve())
          for pop in ["CEU","CHBJPT"] for m in ["r2","dprime"]]
    record=dict(status="PASS" if all(x["passed"] for x in rows) else "PARTIAL",
                release="1.0-6",source_commit=SOURCE_COMMIT,jar_sha256=sha(a.jar),
                tolerances=dict(original_absolute=1e-11,native_absolute=1e-9,palette="exact",pdf="exact 72-dpi bitmap, PDFium 4.30.0"),
                profiles=rows,script_sha256={n:sha(root/n) for n in
                    ["direct_examples.R","original_compare.py","original_export.R","ldheatmap-original.R"]})
    with (root/"ORIGINAL-COMPARISON.json").open("x") as out:
        json.dump(record,out,indent=2,allow_nan=False);out.write("\n")
    print(record["status"],sum(x["pairs"] for x in rows),"source pairs")
    raise SystemExit(0 if record["status"]=="PASS" else 2)
