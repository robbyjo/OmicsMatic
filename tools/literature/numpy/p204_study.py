"""Read Figure S4 from the pinned P204 PDF and audit the authors' MAF and LD source."""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
from xml.etree import ElementTree

import pymupdf


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_sources(folder, receipt):
    for name, item in receipt["members"].items():
        path = folder / name
        if path.stat().st_size != item["bytes"] or digest(path) != item["sha256"]:
            raise ValueError(f"Restore the reference member {name} from its pinned generation")
    article = ElementTree.parse(folder / "PMC12808971.1.xml")
    paragraphs = ["".join(p.itertext()) for p in article.findall(".//p")]
    methods = next(p for p in paragraphs if "numpy (v.1.23.5)" in p.lower())
    assert "MAFs and per-gene LD matrices" in methods and "390,865" in methods
    source = (folder / "generate_sumstats.R").read_text()
    assert "maf <- apply(geno, 2, mean) / 2" in source and "ld <- CorCpp(geno)" in source
    assert "arma::cor(x)" in (folder / "sumstats.cpp").read_text()
    assert "Version: 0.1.1.2" in (folder / "DESCRIPTION").read_text()
    with (folder / "geno.tsv").open() as f:
        data = csv.reader(f, delimiter="\t")
        variants = next(data)
        assert len(variants) == len(set(variants)) == 300
        subjects = 0
        for row in data:
            assert len(row) == len(variants) and set(row) <= {"0","1","2"}
            subjects += 1
        assert subjects == 100
    return {"genotype_fixture_subjects": subjects, "genotype_fixture_variants": len(variants),
            "reported_numpy": "1.23.5", "reported_allelicseries": "1.1.2",
            "package_description_version": "0.1.1.2"}


def tick(drawings, index):
    path = drawings[index]["items"]
    assert len(path) == 1 and path[0][0] == "l"
    return path[0][1]


def scale(value, first, last, low, high):
    return low + (value-first)*(high-low)/(last-first)


def curves(drawings):
    # These are PDF tick strokes rather than text bounding-box centers.
    x_first, x_last = tick(drawings,13).x, tick(drawings,16).x
    y_first, y_last = tick(drawings,7).y, tick(drawings,11).y
    for i in range(4):
        assert abs(scale(tick(drawings,13+i).x,x_first,x_last,-5,-2) - (-5+i)) < .0001
    for i in range(5):
        assert abs(scale(tick(drawings,7+i).y,y_first,y_last,0,1) - i/4) < .0001
    output = {}
    for name, index, legend_index in [("BMV",3,19),("DMV",4,21),("PTV",5,23)]:
        curve = drawings[index]
        assert curve["color"] == drawings[legend_index]["color"]
        steps = []
        for kind,a,b in curve["items"]:
            assert kind=="l" and b.x>=a.x and b.y<=a.y and (a.x==b.x or a.y==b.y)
            if a.x == b.x and b.y < a.y:
                x = 10**scale(a.x,x_first,x_last,-5,-2)
                y = scale(b.y,y_first,y_last,0,1)
                steps.append((x,y))
        assert all(x0<=x1 and y0<=y1 for (x0,y0),(x1,y1) in zip(steps,steps[1:]))
        assert steps[-1][1] > .9999
        output[name] = steps
    return output


def describe_ecdf(ecdfs):
    result = {}
    for name, steps in ecdfs.items():
        xs = [x for x, _ in steps]
        ys = [y for _, y in steps]
        # The regression tests compare paper-level distributions, not individual allele counts.
        at = {str(x):ys[bisect.bisect_right(xs,x)-1] for x in [.0001,.0005,.001]}
        quartiles = {str(q):xs[bisect.bisect_left(ys,q)] for q in [.25,.5,.75,.9]}
        result[name] = {"visible_upward_steps": len(steps), "first_visible_maf": xs[0],
                        "maf_quantiles_from_path": quartiles, "ecdf_at_maf": at}
    return result


def heatmap(page, drawings):
    images = page.get_image_info(xrefs=True)
    assert len(images)==1 and images[0]["width"]==300 and images[0]["height"]==1
    image = images[0]
    palette = pymupdf.Pixmap(page.parent,image["xref"])
    keys = [palette.pixel(j,0) for j in range(palette.width)]
    assert len(keys[0])==3
    x0 = tick(drawings,54).x
    x1 = tick(drawings,58).x
    lo,_,hi,_ = image["bbox"]
    def from_color(j):
        at = lo + (j+.5)*(hi-lo)/len(keys)
        return 10**scale(at,x0,x1,-6,-2)
    for j in range(5):
        assert abs(scale(tick(drawings,54+j).x,x0,x1,-6,-2) - (j-6)) < .001
    data = {}
    for i in range(27,43):
        path = drawings[i]
        assert path["type"]=="f" and len(path["items"])==1 and path["items"][0][0]=="re"
        rect = path["rect"]
        # Four x ticks and four y ticks give row/column labels in increasing MAF order.
        x = (rect.x0+rect.x1)/2
        y = (rect.y0+rect.y1)/2
        col = min(range(4), key=lambda j: abs(x-tick(drawings,49+j).x))
        row = min(range(4), key=lambda j: abs(y-tick(drawings,44+j).y))
        assert abs(x-tick(drawings,49+col).x)<.01 and abs(y-tick(drawings,44+row).y)<.01
        tile = tuple(round(255*v) for v in path["fill"])
        distances = [sum((x-y)**2 for x,y in zip(tile,k)) for k in keys]
        nearest = [j for j,d in enumerate(distances) if d==min(distances)]
        similar = [j for j,k in enumerate(keys) if max(abs(x-y) for x,y in zip(tile,k))<=2]
        assert similar and all(j in similar for j in nearest)
        data[row,col] = {"rgb":list(tile), "mean_r2_graphical":from_color(median(nearest)),
                         "rgb_sensitivity_range": [from_color(min(similar)),from_color(max(similar))]}
    assert len(data)==16
    for row in range(4):
        for col in range(4):
            assert data[row,col] == data[col,row]
    return [[data[row,col] for col in range(4)] for row in range(4)]


def extract(folder, receipt, details):
    audit = verify_sources(folder,receipt)
    with pymupdf.open(folder / "mmc1.pdf") as pdf:
        page = pdf[4]
        txt = page.get_text()
        labels = ["<0.01%","[0.01%,0.05%)","[0.05%,0.1%)","[0.1%,1.0%]"]
        assert "Figure S4:" in txt and all(txt.count(label)==2 for label in labels)
        assert "1e−05\n1e−04\n1e−03\n1e−02" in txt
        assert "10−6 10−5 10−4 10−3 10−2" in txt
        d = page.get_drawings()
        ecdfs = curves(d)
        r2 = heatmap(page,d)
    curves_summary = describe_ecdf(ecdfs)
    if details:
        with details.open("x",newline="") as f:
            w = csv.writer(f,delimiter="\t")
            w.writerow(["variant_class","step","maf_figure","ecdf_figure"])
            for name, steps in ecdfs.items():
                for j,(x,y) in enumerate(steps,1):
                    w.writerow([name,j,x,y])
    # A common integer diploid denominator is testable without imputing any variant counts.
    first = curves_summary["BMV"]["first_visible_maf"]
    denominator = {str(n):{"allele_count_at_first_visible_maf":2*n*first,
                          "distance_to_nearest_integer":abs(2*n*first-round(2*n*first))}
                   for n in [145735,390865]}
    q = [curves_summary[k]["maf_quantiles_from_path"]["0.5"] for k in ["PTV","DMV","BMV"]]
    diag = [r2[i][i]["mean_r2_graphical"] for i in range(4)]
    assert q[0]<q[1]<q[2] and all(a<b for a,b in zip(diag,diag[1:]))
    return {"paper":"P204","doi":"10.1016/j.ajhg.2025.09.012","source_audit":audit,
            "figure":"S4, panels a and b","pymupdf":pymupdf.VersionBind,
            "ecdf":curves_summary,"heatmap_maf_bins":labels,"heatmap":r2,
            "symmetric_off_diagonal_pairs":6,"first_step_constant_denominator_check":denominator,
            "paper_operation":"Per-variant MAF and within-gene LD calculated with NumPy 1.23.5",
            "cohort_fit":"Skipped. The PDF gives aggregate curves and bin means. Participant dosages, variant identifiers and the numerical per-gene LD matrices are unavailable in the published supplement.",
            "figure_precision":"Quantiles are digitized coordinates. Heatmap values interpolate a 300-color log scale. The reported range allows two 8-bit units per color channel; it describes color resolution, not sampling error."}


def package_reference(folder, target):
    """Execute the author's two MAF and LD expressions together with their compiled CorCpp."""
    import subprocess
    import tempfile

    # Keep Rcpp's compiled object and cache in a temporary directory.
    with tempfile.TemporaryDirectory(dir=target.parent) as cache:
        script = r'''
args <- commandArgs(trailingOnly=TRUE)
folder <- args[1]
target <- args[2]
dir.create(target, showWarnings=FALSE)
Rcpp::sourceCpp(file.path(folder, "sumstats.cpp"),cacheDir=args[3],verbose=FALSE)
source(file.path(folder, "generate_sumstats.R"))
geno <- as.matrix(read.delim(file.path(folder,"geno.tsv"),check.names=FALSE))
exprs <- as.list(body(CalcSumstats))[-1]
for (var in c("maf", "ld")) {
  ix <- which(vapply(exprs,function(e) is.call(e) && identical(e[[1]],as.name("<-")) &&
                     identical(e[[2]],as.name(var)),logical(1)))
  stopifnot(length(ix)==1)
  eval(exprs[[ix]], envir=globalenv())
}
stopifnot(length(maf)==ncol(geno),identical(dim(ld),c(ncol(geno),ncol(geno))))
writeBin(as.double(maf),file.path(target,"maf.f64le"),size=8,endian="little")
writeBin(as.double(t(ld)),file.path(target,"ld.row-major.f64le"),size=8,endian="little")
cat(R.version.string, as.character(packageVersion("Rcpp")), as.character(packageVersion("RcppArmadillo")),sep="\n")
'''
        run = subprocess.run(["Rscript","--vanilla","-",str(folder.resolve()),str(target.resolve()),cache],
                             input=script,text=True,capture_output=True)
        if run.returncode:
            raise RuntimeError("Upstream reference failed: "+run.stderr[-1200:])
    with (folder/"geno.tsv").open() as f:
        g = csv.reader(f,delimiter="\t")
        names = next(g)
        geno = list(zip(*[tuple(map(int,row)) for row in g]))
    import struct
    freq = struct.unpack("<"+"d"*len(geno),(target/"maf.f64le").read_bytes())
    corr = struct.unpack("<"+"d"*(len(geno)**2),(target/"ld.row-major.f64le").read_bytes())
    n = len(geno[0])
    sums = list(map(sum,geno))
    maf_error = max(abs(ac/(2*n)-p) for ac,p in zip(sums,freq))
    var = [n*sum(x*x for x in g)-k*k for g,k in zip(geno,sums)]
    assert all(v>0 for v in var)
    cov_error = 0.
    for i,g in enumerate(geno):
        for j,h in enumerate(geno):
            cross = n*sum(x*y for x,y in zip(g,h))-sums[i]*sums[j]
            error = abs(cross/math.sqrt(var[i]*var[j])-corr[i*len(names)+j])
            cov_error = max(cov_error,error)
    assert maf_error<1e-14 and cov_error<1e-12
    return {"scope":"Authors' two MAF/LD expressions and compiled CorCpp on their released example matrix",
            "rows":n,"maf_values":len(freq),"signed_ld_values":len(corr),
            "max_counting_frequency_error":maf_error,"max_integer_product_correlation_error":cov_error,
            "maf_f64le_sha256":digest(target/"maf.f64le"),"ld_row_major_f64le_sha256":digest(target/"ld.row-major.f64le"),
            "r_rcpp_rcpparmadillo_versions":run.stdout.strip().splitlines()[-3:]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference_dir",type=Path)
    cli.add_argument("reference_receipt",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--curve-points",type=Path)
    cli.add_argument("--package-reference",type=Path)
    a = cli.parse_args()
    result = extract(a.reference_dir,json.loads(a.reference_receipt.read_text()),a.curve_points)
    if a.package_reference:
        result["authors_package_example"] = package_reference(a.reference_dir,a.package_reference)
    a.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
