"""Verify StainedGlass 0.6 plot data and original figures. Requires Python 3.11+ and pypdf."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
from xml.etree import ElementTree
from pypdf import PdfReader

PIN = 'b5f9aba274dd7a658663c6ad4d92ae5471b276410cd114c8c1c092acf7a2af3e'
HEADER = ('#query_name\tquery_start\tquery_end\treference_name\t'
          'reference_start\treference_end\tperID_by_events')
R = r"""args <- commandArgs(TRUE)
code <- readLines(args[1])
eval(parse(text=code[1:(grep("^parser <-",code)[1]-1)]))
df <- read_bedpe('panels.tsv')
for (how in c("panel", "shared")) {
    result <- lapply(unique(df$q), function(tag) {
        sub <- copy(df[r == tag & q == tag])
        if (how == "panel") sub$discrete <- get_colors(sub)
        dot <- ggplot_build(make_dot(sub))$data[[1]]
        tri <- ggplot_build(make_tri(sub))$data[[1]]
        tiles <- data.frame(panel=tag,row=seq_len(nrow(sub)),identity=sub$perID_by_events,
                            bin=as.integer(sub$discrete),fill=dot$fill,x=dot$x,y=dot$y,
                            width=max(sub$query_end - sub$query_start))
        vert <- data.frame(panel=tag,row=tri$group,vertex=rep(1:4,nrow(sub)),
                           x=tri$x,y=tri$y,fill=tri$fill)
        list(tiles=tiles,vertices=vert)
    })
    for (part in c("tiles","vertices")) {
        d <- do.call(rbind, lapply(result, function(p) p[[part]]))
        write.table(d,paste0(how,"-",part,".tsv"),quote=FALSE,sep="\t",row.names=FALSE)
    }
}
"""


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write_data(folder):
    sample = [HEADER]
    for name in ('chrA', 'chrB'):
        for i in range(8):
            for j in range(i, 8):
                value = 100.0 if i == j else 82 + ((17*i+5*j) % 88) / 5 if name == 'chrA' else 99.0
                sample.append(f'{name}\t{i*10000}\t{(i+1)*10000}\t{name}\t{j*10000}\t{(j+1)*10000}\t{value}')
    (folder / 'points.tsv').write_bytes(('\n'.join(sample) + '\n').encode())
    for k in range(1, 12):
        name = 'scale' + str(k)
        for i in range(1, 121):
            x = i * 10000
            y = (i*7 % 120 + 1) * 10000
            value = 100.0 - i % k
            sample.append(f'{name}\t{x}\t{x+10000}\t{name}\t{y}\t{y+10000}\t{value}')
    # Exercise ten occupied classes and off-grid coordinates with two window sizes.
    for i in range(1, 11):
        x, y = 10000*i, 10000*(i+1)
        sample.append(f'ten\t{x}\t{x+10000}\tten\t{y}\t{y+10000}\t{i*10}')
    for i in range(1, 74):
        x, y = 7061*i, 9221*(i+1)
        sample.append(f'offset\t{x}\t{x+9753}\toffset\t{y}\t{y+9176}\t{87+i%12}')
    (folder / 'panels.tsv').write_bytes(('\n'.join(sample) + '\n').encode())


def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def figures(path):
    result = {}
    for file in sorted(path.rglob('*')):
        if file.is_dir():
            continue
        name = file.relative_to(path).as_posix()
        if file.suffix == '.png':
            result[name] = digest(file)
        else:
            check(file.suffix == '.pdf', name)
            page, = PdfReader(file).pages
            result[name] = dict(box=list(map(float, page.mediabox)),
                                stream=hashlib.sha256(page.get_contents().get_data()).hexdigest())
    check(len(result) == 18 and sum(s.endswith('.png') for s in result) == 9, 'Wrong number of figures')
    return result


def inputs(root):
    return {name: digest(root / name) for name in ['points.tsv', 'panels.tsv']}


def reference(args, root):
    (root / 'layers.R').write_bytes(R.encode())
    subprocess.run([args.rscript, '--vanilla', 'layers.R', args.script], cwd=root, check=True)
    (root / 'results').mkdir()
    subprocess.run([args.rscript, '--vanilla', args.script, '--bed', 'points.tsv', '--threads', '1',
                    '--prefix', 'plot'], cwd=root, check=True)
    return dict(source=PIN, inputs=inputs(root), figures=figures(root / 'results/plot_figures'),
                tables={p.stem: read(p) for p in root.glob('*-*.tsv')})
def compare(args, root):
    baseline = json.loads(args.baseline.read_text())
    check(baseline['inputs'] == inputs(root) and baseline['source'] == PIN, 'Different fixture or source')
    base = [args.java, '-jar', args.jar, 'stainedglass']
    tables = {}
    for how in ['panel', 'shared']:
        subprocess.run(base + ['plot', '--input', 'panels.tsv', '--out', how, '--scale', how, '--no-config'],
                       check=True, cwd=root)
        dest = root / how
        for plot in ['square.svg', 'triangle.svg']:
            ElementTree.parse(dest / plot)
        for kind in ['tiles', 'vertices']:
            key = how + '-' + kind
            path = dest / (kind + '.tsv')
            actual = read(path)
            expected = baseline['tables'][key]
            for i, (row, ref) in enumerate(zip(actual, expected, strict=True), 1):
                check(row.keys() == ref.keys(), 'Wrong columns')
                for field, text in ref.items():
                    value = row[field]
                    if field in ['x', 'y', 'identity']:
                        # ggplot censors negative coordinates in the built triangular layer.
                        if text == 'NA':
                            ok = kind == 'vertices' and float(value) < 0
                        else:
                            ok = math.isclose(float(text), float(value), abs_tol=1e-7, rel_tol=1e-12)
                    else:
                        ok = text == value
                    check(ok, f'{key} row {i} {field}, expected {text}, got {value}')
            tables[key] = dict(rows=len(actual), sha256=digest(path))
    subprocess.run(base + ['original', '--input', 'points.tsv', '--script', args.script,
                          '--rscript', args.rscript, '--out', 'original', '--no-config'], check=True, cwd=root)
    manifest = (root / 'original/manifest.yaml').read_text(encoding='utf8')
    for key in ['plot_runtime', 'ggplot2 ', 'data.table ', 'RColorBrewer ', 'findpython ']:
        check(key in manifest, 'Missing dependency report entry ' + key)
    check(not (root / 'original/check-runtime.R').exists(), 'Dependency probe leaked')
    plots = figures(root / 'original/results/plot_figures')
    check(plots == baseline['figures'], 'Different figures ' +
          str([p for p in plots if plots[p] != baseline['figures'].get(p)]))
    return dict(source=PIN, jar_sha256=digest(args.jar), baseline_sha256=digest(args.baseline),
                tables=tables, figures=plots, inputs=inputs(root))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', default='java')
    parser.add_argument('--jar', type=Path)
    parser.add_argument('--script', type=Path, required=True)
    parser.add_argument('--rscript', type=Path, required=True)
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    args.script = args.script.resolve(strict=True)
    args.rscript = args.rscript.resolve(strict=True)
    check(digest(args.script) == PIN, 'Use unmodified v0.6 aln_plot.R')
    check(bool(args.jar) == bool(args.baseline), 'Supply both --jar and --baseline for package verification')
    if args.jar:
        args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        write_data(root)
        data = compare(args, root) if args.jar else reference(args, root)
    with args.out.open('x') as f:
        json.dump(data, f, sort_keys=True)
        f.write('\n')
    print(len(data['figures']), 'figures and', len(data['tables']), 'tables')


if __name__ == '__main__':
    main()
