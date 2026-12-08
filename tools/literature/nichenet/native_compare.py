"""Compare native expression detection and NicheNet tables with public data and independent results."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
        return digest.hexdigest()


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(jar, op, out, *args):
    subprocess.run(["java", "-Xmx4g", "-jar", str(jar), "nichenet", op, "--out", str(out), *map(str, args)], check=True)


def save(path, record):
    with path.open("x") as out:
        json.dump(record, out, indent=2, allow_nan=False)
        out.write("\n")


def expression(args):
    import h5py
    import numpy as np
    from scipy.io import mmwrite
    from scipy.sparse import csr_matrix

    dest = args.out
    dest.mkdir(parents=True)
    with h5py.File(args.h5ad) as h5:
        raw = h5["layers/raw"]
        matrix = csr_matrix((raw["data"][:], raw["indices"][:], raw["indptr"][:]), shape=raw.attrs["shape"])
        cells = h5["obs/cell_barcode"].asstr()[:]
        genes = h5["var/gene_names"].asstr()[:]
        gene_ids = h5["var/gene_ids"].asstr()[:]
        annotation = h5["obs/louvain_cell_types"]
        groups = annotation["categories"].asstr()[:][annotation["codes"][:]]
    assert len(genes) == len(set(genes)) and len(cells) == len(set(cells))
    with gzip.open(dest/"matrix.mtx.gz", "wb") as stream:
        mmwrite(stream, matrix.T, symmetry="general")
    (dest/"features.tsv").write_text("".join(f"{i}\t{g}\tGene Expression\n" for i, g in zip(gene_ids, genes)))
    (dest/"barcodes.tsv").write_text("".join(f"{cell}\n" for cell in cells))
    sparse_args = ["--matrix-mtx",dest/"matrix.mtx.gz","--features",dest/"features.tsv","--barcodes",dest/"barcodes.tsv"]
    evidence = []
    selections = {"B": ["B cells"], "CD14": ["CD14+ Monocytes"], "pooled": ["B cells","CD14+ Monocytes"]}
    for key, labels in selections.items():
        selected = np.flatnonzero(np.isin(groups, labels))
        counts = np.asarray((matrix[selected] > 0).sum(axis=0)).ravel()
        selected_file = dest/(key+"-cells.txt")
        selected_file.write_text("".join(f"{cells[i]}\n" for i in selected))
        formats = {"sparse": sparse_args}
        if key == "B":
            dense = dest/"B-expression.tsv.gz"
            with gzip.open(dense, "wt") as stream:
                stream.write("gene\t"+"\t".join(cells[selected])+"\n")
                for gene, row in zip(genes, matrix[selected].T.toarray()):
                    stream.write(gene+"\t"+"\t".join(map(str,row))+"\n")
            formats["dense"] = ["--expression",dense]
        for fmt, inputs in formats.items():
            target = dest/(key+"-"+fmt)
            run(args.jar, "expressed", target, *inputs, "--cells", selected_file, "--pct", "0.1")
            rows = table(target/"detection.tsv")
            expected = [g for g,count in zip(genes,counts) if count/len(selected)>=.1]
            assert (target/"expressed.txt").read_text().splitlines() == expected
            assert [r["gene"] for r in rows] == list(genes)
            for r, count in zip(rows,counts):
                assert int(r["detected_cells"])==count and int(r["selected_cells"])==len(selected)
                assert math.isclose(float(r["fraction"]),count/len(selected),rel_tol=0,abs_tol=1e-15)
                assert (r["expressed"]=="true") == (count/len(selected)>=.1)
            evidence.append(dict(cell_types=labels,format=fmt,selected_cells=len(selected),genes=len(rows),expressed=len(expected)))
    save(dest/"expression-check.json", dict(status="PASS",jar_sha256=sha(args.jar),source_sha256=sha(args.h5ad),
        source="Healthy human PBMC3k, layers/raw, supplied Louvain cell-type annotations",shape=list(map(int,matrix.shape)),
        nonzero_cells_by_genes=int(matrix.nnz),threshold=.1,checks=evidence))


def compare(args):
    native = table(args.native/"activities.tsv")
    direct = table(args.direct/"activities.tsv")
    by_ligand = {row["test_ligand"]: row for row in direct}
    assert len(native)==len(direct)==len(by_ligand)
    assert {r["test_ligand"] for r in native} == set(by_ligand)
    maxima = {}
    missing = {}
    for key in ["auroc","aupr","aupr_corrected","pearson"]:
        maximum = 0.0
        count = 0
        for row in native:
            a, b = row[key], by_ligand[row["test_ligand"]][key]
            if a in {"NA","NaN",""} or b in {"NA","NaN",""}:
                assert a in {"NA","NaN",""} and b in {"NA","NaN",""}
                count += 1
            else:
                maximum = max(maximum,abs(float(a)-float(b)))
        assert maximum <= args.tolerance, (key,maximum)
        maxima[key] = maximum
        missing[key] = count
    assert all(r["rank"] == by_ligand[r["test_ligand"]]["rank"] for r in native)
    links = {}
    for name,keys in [("target-links.tsv",("ligand","target")),("receptor-links.tsv",("from","to"))]:
        a,b = table(args.native/name),table(args.direct/name)
        def ordered(rows):
            return sorted(rows, key=lambda r: tuple(r[k] for k in keys)+(float("-inf") if r["weight"] in ("NA","NaN","") else float(r["weight"]),))
        assert len(a)==len(b)
        maximum=0.0
        for x,y in zip(ordered(a),ordered(b)):
            assert tuple(x[k] for k in keys)==tuple(y[k] for k in keys)
            if x["weight"] in ("NA","NaN","") or y["weight"] in ("NA","NaN",""):
                assert x["weight"] in ("NA","NaN","") and y["weight"] in ("NA","NaN","")
            else:
                maximum=max(maximum,abs(float(x["weight"])-float(y["weight"])))
        assert maximum<=args.tolerance,(name,maximum)
        links[name]=dict(rows=len(a),max_abs_weight_difference=maximum)
    save(args.out, dict(status="PASS",jar_sha256=sha(args.jar),rank=args.rank,ligands=len(native),
        maximum_absolute_difference=maxima,missing_scores=missing,exact_min_ranks=True,links=links,
        native_activities_sha256=sha(args.native/"activities.tsv"),original_activities_sha256=sha(args.direct/"activities.tsv")))


def candidates(args):
    def lines(path): return set(path.read_text().splitlines())
    receiver, sender = lines(args.receiver), lines(args.sender)
    with (gzip.open if args.model.suffix == ".gz" else open)(args.model,"rt",newline="") as stream:
        modeled = set(next(csv.reader(stream, delimiter="\t"))[1:])
    edges = list(dict.fromkeys((r["from"],r["to"]) for r in table(args.network)
                               if r["from"] in sender and r["from"] in modeled and r["to"] in receiver))
    run(args.jar, "candidates", args.out, "--sender", args.sender, "--receiver", args.receiver,
        "--model", args.model, "--lr-network", args.network)
    assert [(r["from"],r["to"]) for r in table(args.out/"candidate-links.tsv")] == edges
    ligands = list(dict.fromkeys(k for k,v in edges))
    assert (args.out/"candidates.txt").read_text().splitlines() == ligands
    save(args.out/"candidate-check.json", dict(status="PASS",jar_sha256=sha(args.jar),ligands=len(ligands),
         edges=len(edges),observed_sender_genes=len(sender),observed_receiver_genes=len(receiver),model_columns=len(modeled)))


def benchmark(args):
    """Run each stated ranking choice on the original measured PBMC contrasts."""
    base = args.source / "input"
    args.out.mkdir(parents=True)
    metrics = [("monocytes","aupr_corrected",15,250),("monocytes","pearson",10,100),
               ("t-cells","auroc",15,150),("t-cells","aupr",None,30)]
    for group, metric, n_ligands, n_targets in metrics:
        selected = base/group
        label = group+"-"+metric
        out = args.out/label
        params = ["--model",base/"model.tsv.gz","--geneset",selected/"geneset.txt",
                  "--background",selected/"background.txt","--ligands",selected/"ligands.txt",
                  "--rank-by",metric,"--top-targets",n_targets,"--receptors",selected/"receptors.txt",
                  "--lr-network",base/"lr.tsv","--weighted-lr",base/"weighted-lr.tsv"]
        if n_ligands is not None: params.extend(["--top-ligands",n_ligands])
        run(args.jar,"activity",out,*params)
        compare(argparse.Namespace(native=out,direct=args.source/"direct"/label,jar=args.jar,
                                   out=out/"parity.json",rank=metric,tolerance=1e-11))
    for group in ["monocytes","t-cells"]:
        selected = base/group
        out = args.out/(group+"-candidates")
        candidates(argparse.Namespace(sender=selected/"sender-expressed.txt",receiver=selected/"background.txt",
                                      model=base/"model.tsv.gz",network=base/"lr.tsv",jar=args.jar,out=out))
        assert set((out/"candidates.txt").read_text().splitlines()) == set((selected/"ligands.txt").read_text().splitlines())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="op",required=True)
    for op, names in [("benchmark",["source"]),("expression",["h5ad"]),("compare",["native","direct"]),("candidates",["sender","receiver","model","network"])]:
        s = sub.add_parser(op)
        for key in ["jar","out"] + names: s.add_argument("--"+key,type=Path,required=True)
        if op=="compare":
            s.add_argument("--rank",required=True)
            s.add_argument("--tolerance",type=float,default=1e-11)
    args = p.parse_args()
    {"benchmark":benchmark,"expression":expression,"compare":compare,"candidates":candidates}[args.op](args)
