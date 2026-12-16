"""Verify the native marker transform against P040 arithmetic and CRAN rrscale 1.0."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit('Run without -O to enable verification.')


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read(p):
    with p.open(encoding='utf-8', newline='') as f:
        return list(csv.reader(f, delimiter='\t'))


def run(name, op, *opts, expected=0):
    path = root/name
    p = subprocess.run([args.java, '-jar', args.jar, 'rrscale', op, '--input', raw, *opts,
                        '--out', path, '--no-config', '--no-log'], cwd=root,
                       capture_output=True, text=True, timeout=120)
    assert p.returncode == expected, (p.stdout, p.stderr)
    assert json.loads((path/'analysis-status.json').read_text())['exit_code'] == expected
    if expected:
        assert ('FAIL2' if expected == 2 else 'SKIP3') in p.stderr
        assert not list(path.glob('*.tsv'))
    else:
        assert 'nonfinite' in (path/'WARNINGS.md').read_text()
    return path


def compare(file, ref, columns):
    header, *rows = read(file)
    assert header == ['marker', *columns]
    assert [r[0] for r in rows] == ['A','B','C','D']
    max_error = 0
    for row, target in zip(rows, read(root/(ref+'.tsv')), strict=True):
        for found, expected in zip(row[1:], target, strict=True):
            if expected in ('NA','NaN','Inf','-Inf'):
                assert found == expected, (file, found, expected)
            else:
                actual, v = float(found), float(expected)
                error = abs(actual-v)/abs(v) if v else abs(actual-v)
                assert math.isfinite(actual) and error < 2e-13, (file, found, expected)
                max_error = max(max_error, error)
    return max_error


parser = argparse.ArgumentParser(description=__doc__)
for name in ('java','jar','rscript','source','work','receipt'):
    parser.add_argument('--'+name, type=lambda s: Path(s).resolve(), required=True)
args = parser.parse_args()
root = args.work
root.mkdir(parents=True)
assert not args.receipt.exists()
assert sha(args.source) == 'd3af992cd27a2fcb4eeda0fbd36e384a2aee0c333c67082d4f61fa6c3a0b82ed'
cells = ['001','002','003','004','005','006']
raw = root/'raw.tsv'
raw.write_text('marker\t'+'\t'.join(cells)+'\n'
               'A\t-1\t0\t3.5\t12\t1e-12\t-1e-8\n'
               'B\t5\t17\t35\t-4.5\t0\t901\n'
               'C\tNA\t5\tNaN\t2\tInf\t-Inf\n'
               'D\t1e300\t-1e300\t1e100\t1e-300\t-2.5\t4\n')
mapping = root/'mapping.tsv'
mapping.write_text('cell\tsample_id\n002\tY\n001\tX\n005\tZ\n004\tY\n006\tZ\n003\tX\n')
# Explicit NA, NaN and infinity labels keep the reference distinctions visible.
script = root/'check.R'
script.write_text(r"""
source(commandArgs(TRUE)[1])
x <- as.matrix(read.delim("raw.tsv",row.names=1,check.names=FALSE))
write <- function(data,name) {
    result <- matrix(sprintf("%.17g",data),nrow=nrow(data))
    write.table(result,paste0(name,".tsv"),quote=FALSE,sep="\t",row.names=FALSE,col.names=FALSE)
}
write(base::asinh(x/1),"direct")
av <- cbind(rowMeans(x[,c(1,3)]),rowMeans(x[,c(2,4)]),rowMeans(x[,c(5,6)]))
write(av,"means")
write(base::asinh(av),"image")
lambdas <- c(0,1,-0.5,3)
for (i in seq_along(lambdas)) {
    lambda <- lambdas[i]
    write(asinh$T(x,lambda),paste0("asinh",i))
    write(asinh$T(x,lambda,inverse=TRUE),paste0("inverse",i))
    write(asinh$T_deriv(x,lambda),paste0("derivative",i))
}
writeLines(R.version.string,"version.txt")
""")
subprocess.run([args.rscript, '--vanilla', script, args.source], check=True, cwd=root, timeout=60)
result = run('notebook','asinh','--images',mapping)
assert read(result/'images.tsv') == [['sample_id','cells'],['X','2'],['Y','2'],['Z','2']]
errors = [compare(result/'transformed.tsv','direct',cells),
          compare(result/'image-means.tsv','means',['X','Y','Z']),
          compare(result/'image-transformed.tsv','image',['X','Y','Z'])]
for i, value in enumerate([0,1,-0.5,3],1):
    for op in ('asinh','inverse','derivative'):
        ref = op+str(i)
        test = run('test-'+ref, op, '--lambda', str(value))
        errors.append(compare(test/'transformed.tsv',ref,cells))
run('bad','asinh','--lambda','NaN',expected=2)
run('missing','asinh','--images',root/'absent',expected=3)
receipt = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
               source_sha256=sha(args.source), runtime=(root/'version.txt').read_text().strip(),
               synthetic=True, exits=[0,2,3], lambdas=[0,1,-0.5,3], matrices=len(errors),
               max_relative_error=max(errors))
with args.receipt.open('x',encoding='utf-8') as f:
    print(json.dumps(receipt,indent=2),file=f)
print(receipt)
