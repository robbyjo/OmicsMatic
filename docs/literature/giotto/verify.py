"""Cross-check Giotto 4.0.5 using checked R sources, synthetic matrices and optional GSM3943045."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile

SOURCES = {
    "auxiliary_giotto.R": "ceed40c7319a16b85200edc1944b3489d122eef41bf8df50bf822b3d1eaf254f",
    "flex_functions.R": "acb6fcbc8626646a88f97fe752f9bcfdef18fdcd284727f19f5d6091e9171bca",
}
PUBLIC = "6e2b6d7d04ae9f4875722c48849e5527531ef269eb02ff9a7dd02c04dd047745"

# The accessors below replace Giotto's object storage, leaving each computational R function intact.
ORACLE = r'''a <- commandArgs(trailingOnly=TRUE)
.libPaths(c(a[1], .libPaths()))
library(data.table)
setDTthreads(2)
source(file.path(a[2], "flex_functions.R"))
source(file.path(a[2], "auxiliary_giotto.R"))
set_default_spat_unit <- function(...) "cell"
set_default_feat_type <- function(...) "rna"
get_expression_values <- function(gobject, values, ...) gobject[[values]]
subsetGiotto <- function(gobject, cell_ids, feat_ids, ...) {
    gobject$raw <- gobject$raw[feat_ids,cell_ids,drop=FALSE]
    gobject
}
update_giotto_params <- function(gobject, ...) gobject
create_expr_obj <- function(name, exprMat, ...) list(name=name, data=exprMat)
set_expression_values <- function(gobject, values) {
    gobject[[values$name]] <- values$data
    gobject
}
profile <- a[4]
x <- fread(a[3], header=TRUE, sep="\t", colClasses=c(GENE="character"), na.strings=NULL)
mat <- as.matrix(x[, -1])
rownames(mat) <- x$GENE
obj <- structure(list(raw=mat), class="giotto")
rm(mat,x)
invisible(gc())
normalize <- function(g, s) normalizeGiotto(g, scalefactor=s, verbose=FALSE)
if (profile=="marrow-script") {
    g <- normalize(filterGiotto(obj,min_det_feats_per_cell=200,expression_values="raw",verbose=FALSE),6000)
} else {
    thresholds <- switch(profile, "scrna-paper"=c(50,500,6000), "visium-paper"=c(50,1000,6000),
                         "visium-script"=c(20,70,6000), "xenium"=c(3,5,5000))
    g <- normalize(filterGiotto(obj,expression_threshold=1,feat_det_in_min_cells=thresholds[1],
                   min_det_feats_per_cell=thresholds[2],verbose=FALSE),thresholds[3])
}
keep <- rep(TRUE,ncol(g$raw))
if (profile=="scrna-paper") {
    m <- addFeatsPerc(g, expression_values=a[5], feats=c("MT1","MT2"), return_gobject=FALSE)
    keep <- m <= 15
    write.table(m, "mt.tsv", quote=FALSE, row.names=FALSE, col.names=FALSE)
    g$raw <- g$raw[,keep,drop=FALSE]
    g$normalized <- g$normalized[,keep,drop=FALSE]
    g$scaled <- g$scaled[,keep,drop=FALSE]
}
layer <- if (profile %in% c("marrow-script","xenium")) "raw" else "normalized"
f <- addFeatStatistics(g,expression_values=layer,return_gobject=FALSE)
p <- addCellStatistics(g,expression_values=layer,return_gobject=FALSE)
fwrite(f, "feats.tsv", sep="\t", na="NaN")
fwrite(p, "stats.tsv", sep="\t", na="NaN")
for (slot in c("normalized","scaled")) {
    writeBin(as.double(t(g[[slot]])), paste0(slot,".bin"), endian="little")
}
print(dim(g$raw))
print(sum(is.na(g$scaled)))
print(sessionInfo())
'''

def compare(rdir, output):
    def tsv(path):
        with path.open(encoding='utf-8', newline='') as f:
            return list(csv.reader(f, delimiter='\t'))

    def close(a, b):
        nonlocal fields, undefined, max_error
        fields += 1
        if math.isnan(a):
            assert math.isnan(b), (fields, a, b)
            undefined += 1
        else:
            assert math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-10), (fields, a, b)
            max_error = max(max_error, abs(a - b))

    fields = undefined = 0
    max_error = 0
    names = {}
    for table, ref in [('features', 'feats'), ('cells', 'stats')]:
        x = tsv(rdir / (ref + '.tsv'))
        y = tsv(output / (table + '.tsv'))
        assert x[0] == y[0] and len(x) == len(y)
        names[table] = [r[0] for r in x[1:]]
        for old, new in zip(x[1:], y[1:]):
            assert old[0] == new[0] and len(old) == len(new)
            for a, b in zip(old[1:], new[1:]):
                close(float(a), float(b))
    if (rdir / 'mt.tsv').is_file():
        old = tsv(rdir / 'mt.tsv')
        new = [r for r in tsv(output / 'cell-filter.tsv')[1:] if r[-1] != 'low_features']
        assert len(old) == len(new)
        for a, b in zip(old, new):
            close(float(a[0]), float(b[3]))
    chunk = struct.Struct('<' + str(len(names['cells'])) + 'd')
    for layer in ['normalized', 'scaled']:
        with (output / (layer + '.tsv')).open(encoding='utf-8', newline='') as f, \
                (rdir / (layer + '.bin')).open('rb') as original:
            reader = csv.reader(f, delimiter='\t')
            assert next(reader) == ['GENE'] + names['cells']
            for gene in names['features']:
                row = next(reader)
                assert row[0] == gene and len(row) == 1 + len(names['cells'])
                for a, b in zip(chunk.unpack(original.read(chunk.size)), row[1:]):
                    close(a, float(b))
            assert next(reader, None) is None and not original.read(1)
    return dict(features=len(names['features']), cells=len(names['cells']),
                fields=fields, undefined=undefined, max_absolute_error=max_error)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def fixture(path):
    with path.open('w', encoding='utf-8', newline='\n') as f:
        f.write('GENE\t' + '\t'.join('C'+str(i) for i in range(109)) + '\n')
        for j in range(1120):
            gene = 'MT'+str(j+1) if j < 2 else 'G'+str(j)
            row = []
            for i in range(109):
                v = 1 + ((i*13 + j*17 + i*j) % 11)
                if i % 9 == 0 and j < 2:
                    v = 1500
                if i == 108 and j >= 5 or i == 107 and j >= 500:
                    v = 0
                if j >= 1100 and i >= [2, 3, 19, 20, 49, 50, 99, 100][j % 8]:
                    v = 0
                row.append(str(v))
            f.write(gene + '\t' + '\t'.join(row) + '\n')


def verify(opts, folder):
    for filename, digest in SOURCES.items():
        assert sha(opts.source / filename) == digest, filename
    script = folder / 'oracle.R'
    script.write_text(ORACLE, encoding='utf-8')
    syn = folder / 'counts.tsv'
    fixture(syn)
    mito = folder / 'mt.list'
    mito.write_text('MT1\nMT2\n', encoding='utf-8')
    report = dict(jar_sha256=sha(opts.jar), source_sha256=SOURCES,
                  synthetic={}, exit_codes={'missing': 3, 'invalid': 2})

    def java(profile, input_file, destination, layer='', expected=0):
        cmd = [opts.java, '-jar', opts.jar, 'giotto', 'prepare', '--counts', input_file,
               '--profile', profile, '--out', destination]
        if layer:
            cmd += ['--mito', mito, '--mito-layer', layer]
        p = subprocess.run(cmd + ['--no-config', '--no-log'], cwd=folder, capture_output=True, timeout=300)
        assert p.returncode == expected, (profile, p.stderr[-800:])
        assert json.loads((destination/'analysis-status.json').read_text())['exit_code'] == expected
        if expected:
            assert ('SKIP3' if expected == 3 else 'FAIL2') in (destination/'WARNINGS.md').read_text()
            assert not list(destination.glob('*.tsv'))

    def check(profile, file, layer=''):
        d = folder / (profile + '-' + file.stem + layer)
        d.mkdir()
        table = file
        if file.suffix == '.gz':
            table = d / 'counts.tsv'
            with gzip.open(file, 'rb') as f, table.open('wb') as t:
                shutil.copyfileobj(f, t)
        p = subprocess.run([opts.rscript, '--vanilla', script, opts.rlib, opts.source, table,
                            profile, layer or 'none'], cwd=d, capture_output=True, timeout=300)
        if p.returncode:
            raise RuntimeError(p.stderr[-1200:])
        java(profile, file, d/'result', layer)
        return compare(d, d/'result')

    for profile in ('marrow-script', 'visium-paper', 'visium-script', 'xenium'):
        report['synthetic'][profile] = check(profile, syn)
    for layer in ('raw', 'normalized'):
        report['synthetic']['scrna-paper-'+layer] = check('scrna-paper', syn, layer)
    java('xenium', folder/'absent.tsv', folder/'missing', expected=3)
    bad = folder/'bad.tsv'
    bad.write_text('GENE\tC1\tC2\nG\t3.5\t0\n', encoding='utf-8')
    java('xenium', bad, folder/'invalid', expected=2)
    if opts.marrow:
        assert sha(opts.marrow) == PUBLIC
        report['GSM3943045'] = dict(sha256=PUBLIC, profile='marrow-script', input_cells=10000,
                                   input_features=17396, **check('marrow-script', opts.marrow))
    return report


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions before running the reference check')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--java', default='java')
    ap.add_argument('--rscript', default='Rscript')
    for key in ('jar', 'source', 'rlib', 'marrow', 'out'):
        ap.add_argument('--'+key, type=lambda s: Path(s).resolve(), required=key!='marrow')
    args = ap.parse_args()
    with tempfile.TemporaryDirectory(prefix='giotto-') as tmp:
        report = verify(args, Path(tmp))
    with args.out.open('x', encoding='utf-8', newline='\n') as output:
        json.dump(report, output, indent=2, sort_keys=True)
        output.write('\n')
    print(json.dumps(report))
