# SPDX-License-Identifier: GPL-3.0-or-later
"""P153 human numerical benchmark. No raw features, study participants or sequence inputs."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import random
import subprocess
import tempfile
from urllib.request import urlopen

ROOT = "https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/"
NOTEBOOK = "2.Prediction/GM12878/DIRECTNET/DIRECTNET.250213.ipynb"
NOTE_SHA = "f752cac9a01f029965474afbb0213aafa628edf5da0f2fb08b8c42cf680b85a3"
METRICS = "3.Benchmarking/CRISPR/Fig.2/"
SOURCES = {
    "K562_This_Study": ("sc.250425.K562.IGVF.ignore_TPM",
                        "a0b4f8cfaf98ebfe40faf862ebfae1b718ee077dc8c3f8437ef58ecdeff37bcf",
                        "9e48a255f4c7b33ea92509816ce3879e1c67b55e016031441e786f4423fb608d"),
    "K562_Wang": ("sc.250425.K562.Wang.ignore_TPM",
                  "3b592a5b0acf27889010e732281d0d202801a54e0eb58787bfdb7dc1725da749",
                  "eeaeddeecca516f2b814d4ce41fdc6fa16be6722e546f1fee2ea789d3299cb72"),
    "K562_Xu": ("sc.250425.K562.Xu.cv.ignore_TPM",
                "aec68a7bd308d8310a48447f34a4f43b1c083f79154411df109dc011f8dc4747",
                "5e0b35f4b2efbc711274f682a9eeb5bb5073fbf89d3f291809f6e2dea08e4f9f")
}

# Invoke only the pinned numerical aggregation function, adapted to anonymous
# matrix containers. The original notebook itself is never run.
REFERENCE = r"""
argv <- commandArgs(TRUE)
.libPaths(c(argv[1], .libPaths()))
library(xgboost)
library(Matrix)
source("aggregation.R")
setClass("MatrixBox",slots=c(counts="matrix"))
setClass("NumericBox",slots=c(assays="list"))
a <- read.delim("layout.tsv",row.names=1,stringsAsFactors=FALSE)
d <- read.delim("counts.tsv",row.names=1)
xx <- yy <- NULL
members <- list()
for (cl in unique(a$cluster)) {
    ii <- which(a$cluster==cl)
    mat <- t(as.matrix(d[ii,]))
    xx0 <- mat[5:9,,drop=FALSE]
    yy0 <- mat[1:3,,drop=FALSE]
    pack <- function(x) if(length(ii)>50) list(counts=x) else new("MatrixBox",counts=x)
    box <- new("NumericBox",assays=list(RNA=pack(yy0),ATAC=pack(xx0)))
    out <- generate_aggregated_data.modified(box,as.matrix(a[ii,c("u","v")]),
                         k_neigh=50,atacbinary=TRUE,max_overlap=.5,seed=123,verbose=FALSE)
    xx <- cbind(xx,out$atac)
    yy <- cbind(yy,out$rna)
    for (j in seq_len(nrow(out$cell_sample))) {
        pos <- as.integer(unlist(out$cell_sample[j,]))
        members[[length(members)+1L]] <- rownames(a)[ii[pos]]
    }
}
write.table(data.frame(block=rep(seq_along(members),lengths(members)),cell=unlist(members)),
            "ref_members.tsv",row.names=FALSE,quote=FALSE,sep="\t")
pred <- lapply(seq_len(nrow(yy)),function(i) {
    fit <- xgboost(data=t(xx), label=as.numeric(yy[i,]), params=list(eta=.3,max_depth=6,
        min_child_weight=1,subsample=1,colsample_bytree=1,lambda=1),
        objective="reg:squarederror",nthread=1,nrounds=100,verbose=0)
    imp <- xgb.importance(model=fit)
    data.frame(response=rownames(yy)[i],predictor=imp$Feature,gain=imp$Gain)
})
z <- do.call(rbind,pred)
z$function_type <- ifelse(z$gain>max(.001,median(z$gain)), "HC",
                          ifelse(z$gain>min(.001,quantile(z$gain,.25)),"MC","LC"))
write.table(z,"ref_gain.tsv",quote=FALSE,row.names=FALSE,sep="\t")
"""


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def controls(folder):
    rng = random.Random(849)
    labels = ["s"]*40+["t"]*51+["w"]*251+["x"]*520
    with (folder/"layout.tsv").open("w") as f, (folder/"counts.tsv").open("w") as g:
        f.write("cell\tcluster\tu\tv\n")
        g.write("cell\ty1\ty2\ty3\tz0\tx1\tx2\tx3\tx4\tx5\n")
        for i,c in enumerate(labels):
            x,y = rng.random(),rng.random()
            v = [rng.randrange(4) for j in range(5)]
            f.write(f"c{i}\t{c}\t{x}\t{y}\n")
            g.write(f"c{i}\t{v[0]+v[2]}\t{v[4]}\t{v[3]}\t0\t"+"\t".join(map(str,v))+"\n")
    (folder/"pairs.tsv").write_text("response\tpredictor\n"+
        "".join(f"{v}\tx{i}\n" for v in ["y1","y2","y3","z0"] for i in range(1,6)))


def verify(a, d):
    pins = {}

    def obtain(name, suffix, expected):
        path = a.source/name
        if path.is_file():
            b = path.read_bytes()
        else:
            with urlopen(ROOT+suffix, timeout=90) as f:
                b = f.read(5000000)
        if sha256(b).hexdigest()!=expected:
            raise ValueError("Unexpected source digest for "+name)
        pins[ROOT+suffix] = expected
        dest = d/name
        dest.write_bytes(b)
        return dest

    def run(op, key, src, *flags, code=0):
        dest = d/key
        p = subprocess.run([a.java,"-jar",a.jar,"direct-net",op,"--input",src,*flags,
                            "--out",dest,"--no-config","--no-log"], cwd=d, timeout=160)
        assert p.returncode==code, (key,p.returncode)
        if code:
            assert {f.name for f in dest.iterdir()}=={"WARNINGS.md","analysis-status.json","manifest.yaml"}
        return dest

    b = obtain("author2.ipynb",NOTEBOOK,NOTE_SHA)
    cells = ["".join(c["source"]) for c in json.loads(b.read_bytes())["cells"] if c["cell_type"]=="code"]
    assert "generate_aggregated_data.modified = function" in cells[14]
    assert "nrounds = 100" in cells[17] and "dist.max = dist.max" in cells[19]
    (d/"aggregation.R").write_text(cells[14], encoding="utf-8")
    (d/"reference.R").write_text(REFERENCE, encoding="utf-8")
    controls(d)
    lib = a.library or a.source/"rlib"
    assert lib.is_dir(), "Supply --library with FNN and XGBoost"
    subprocess.run([a.rscript,"--vanilla",d/"reference.R",lib],cwd=d,check=True,timeout=120)
    fit = ["--counts",d/"counts.tsv","--pairs",d/"pairs.tsv","--rscript",a.rscript]
    primary = run("fit","primary",d/"layout.tsv",*fit,"--overlap","notebook","--library",lib)
    other = run("fit","accepted",d/"layout.tsv",*fit,"--overlap","accepted","--library",lib)
    run("fit","absent",d/"layout.tsv",*fit,"--overlap","notebook","--library",d/"absent-lib",code=3)
    members = read(primary/"memberships.tsv")
    assert members == read(d/"ref_members.tsv")
    sizes = [[int(r["used"]) for r in read(path/"neighborhoods.tsv")] for path in (primary,other)]
    assert sizes==[[1,2,6,13],[1,1,5,12]]
    assert sum(r["retained_trial"]=="TRUE" for r in read(primary/"neighborhoods.tsv"))==3
    assert read(primary/"models.tsv")[-1]["status"]=="CONSTANT_RESPONSE"

    def gains(file):
        return {(r["response"],r["predictor"]):(float(r["gain"]),r["function_type"]) for r in read(file)}
    original, actual = gains(d/"ref_gain.tsv"), gains(primary/"importance.tsv")
    assert original.keys()==actual.keys() and len(actual)==15
    assert all(actual[k][1]==v[1] for k,v in original.items())
    gain_error = max(abs(actual[k][0]-v[0]) for k,v in original.items())
    assert gain_error<1e-12

    curves = {}
    for key, (folder,pr_hash,summary_hash) in SOURCES.items():
        prefix = METRICS+key+"/"+folder+"/"
        pr = obtain(key+"-pr_table.txt.gz",prefix+"pr_table.txt.gz",pr_hash)
        summary = obtain(key+"-performance_summary.txt",prefix+"performance_summary.txt",summary_hash)
        expected, = [r for r in read(summary) if r["pred_uid"]=="DIRECTNET.Importance"]
        row, = read(run("benchmark",key,pr)/"benchmark.tsv")
        error = max(abs(float(row[col])-float(expected[ref])) for col,ref in
                    [("auprc","AUPRC"),("precision70","PrecMinSens"),("threshold70","thresholdMinSens")])
        assert error < 1e-13
        curves[key] = dict(rows=int(row["rows"]), auprc=float(row["auprc"]),
                           precision70=float(row["precision70"]), max_error=error)
    return dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), sources=pins,
                runtime=read(primary/"runtime.tsv")[0], memberships=len(members), groups=sizes,
                gains=len(actual), max_gain_error=gain_error, published_curves=curves,
                scope="Synthetic aggregation and gains, released cohort curves. No original cohort refit.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","out","java","jar","rscript","library"):
        parser.add_argument("--"+key,type=lambda s:Path(s).absolute(),required=key!="library")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as td:
        report = verify(args, Path(td))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2,sort_keys=True)
        f.write("\n")
