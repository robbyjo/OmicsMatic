"""Run SnapATAC2 2.4.0 operations used for the adult mouse brain atlas."""
import argparse
import csv
import gzip
import hashlib
from importlib import metadata
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def barcode_indices(data, source):
    with source.open(encoding="utf8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if next(rows, []) != ["barcode"]:
            raise ValueError("Use one column named barcode for the requested cell subset.")
        wanted = set()
        for row in rows:
            if len(row) != 1 or not row[0].strip() or row[0] in wanted:
                raise ValueError("Barcode subset contains an empty, repeated or malformed ID.")
            wanted.add(row[0])
    indices = [i for i, name in enumerate(data.obs_names) if name in wanted]
    if not indices or len(indices) != len(wanted):
        raise ValueError("Select one or more existing, unique cell barcodes from this H5AD.")
    return indices


def copy_cells(snap, source, output, barcodes):
    if barcodes is None:
        shutil.copyfile(source, output)
        return snap.read(output, backed="r+")
    data = snap.read(source, backed="r")
    try:
        return data.subset(obs_indices=barcode_indices(data, barcodes), out=output)
    finally:
        data.close()


def fragments(snap, args, out, notes):
    tag, pattern = args.barcode_tag, args.barcode_regex
    if not tag and not pattern:
        pattern = r"^(\w+):.+"
    target = out / "fragments.tsv.gz"
    stat = snap.pp.make_fragment_file(
        bam_file=args.bam, output_file=target, is_paired=True,
        barcode_tag=tag, barcode_regex=pattern, shift_left=4, shift_right=-5,
        min_mapq=args.min_mapq, chunk_size=args.chunk_size)
    (out / "alignment-statistics.txt").write_text(str(stat) + "\n", encoding="utf8")
    rows = reads = 0
    with gzip.open(target, "rt", encoding="utf8") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 5 or not fields[3] or not 0 <= int(fields[1]) < int(fields[2]) or int(fields[4]) <= 0:
                raise ValueError("The original engine returned a malformed fragment row.")
            rows += 1
            reads += int(fields[4])
    if not rows:
        notes.append("No fragments passed. Check barcode extraction, paired alignments, mapping quality and reference.")
    return {"fragment_rows": rows, "fragment_multiplicity_sum": reads,
            "barcode_tag": tag, "barcode_regex": pattern, "min_mapq": args.min_mapq,
            "shift_left": 4, "shift_right": -5}, rows > 0


def gene_activity(snap, args, out, notes):
    with tempfile.TemporaryDirectory(dir=out.parent) as temporary:
        data = (copy_cells(snap, args.input, Path(temporary) / "subset.h5ad", args.barcodes)
                if args.barcodes else snap.read(args.input, backed="r"))
        try:
            genes = snap.pp.make_gene_matrix(data, gene_anno=args.annotation, file=out / "activity.h5ad",
                                             use_x=False, id_type="gene", inplace=False)
            try:
                cells, n_genes = genes.shape
                if cells != data.n_obs or list(genes.obs_names) != list(data.obs_names):
                    raise ValueError("Gene matrix cell IDs differ from the input. Inspect the H5AD axes.")
                if not cells or not n_genes:
                    notes.append("Empty cell or gene axis. Check genome build, annotation and input barcodes.")
                return {"cells": cells, "genes": n_genes, "source": "insertion",
                        "id_type": "gene"}, bool(cells and n_genes)
            finally:
                genes.close()
        finally:
            data.close()


def cluster(snap, args, out, notes):
    import numpy as np
    from sklearn.metrics import silhouette_score

    levels = [float(r) for r in args.resolutions.split(",")]
    if not levels or len(set(levels)) != len(levels) or any(not math.isfinite(x) or x <= 0 for x in levels):
        raise ValueError("Use distinct, finite, positive comma-separated Leiden resolutions.")
    dimensions = args.components if args.components is not None else (50 if args.level <= 2 else 30)
    target = out / "cluster.h5ad"
    data = copy_cells(snap, args.input, target, args.barcodes)
    try:
        n = data.n_obs
        if n <= max(dimensions, args.neighbors):
            raise ValueError("Use fewer components and neighbors than the number of selected cells.")
        contigs = list(data.uns["reference_sequences"]["reference_seq_name"])
        chosen = args.chromosomes.split(",") if args.chromosomes else ["chr"+str(i) for i in range(1, 20)] + ["chrX","chrY"]
        if len(chosen) != len(set(chosen)) or any(not c.strip() for c in chosen):
            raise ValueError("Use a comma-separated list of distinct chromosome names.")
        active = [c for c in contigs if c in chosen]
        if not active or (args.chromosomes and set(chosen) != set(active)):
            raise ValueError("Chromosome names do not match the H5AD reference. Set --chromosomes explicitly.")
        excluded = [c for c in contigs if c not in chosen]
        snap.pp.add_tile_matrix(data, bin_size=500, exclude_chroms=excluded, inplace=True)
        features = 99999999 if args.level == 1 else 500000
        snap.pp.select_features(data, n_features=features, filter_lower_quantile=0.005,
                                filter_upper_quantile=0.005, blacklist=args.blacklist, max_iter=1, inplace=True)
        selected = int(np.sum(data.var["selected"].to_numpy()))
        if dimensions >= selected:
            raise ValueError("Choose fewer spectral components than selected variable features.")
        snap.tl.spectral(data, n_comps=dimensions, features="selected", random_state=args.seed,
                         sample_size=None, distance_metric="cosine", weighted_by_sd=True, inplace=True)
        coords = data.obsm["X_spectral"]
        if coords.ndim != 2 or coords.shape[0] != n or not 0 < coords.shape[1] <= dimensions or not np.isfinite(coords).all():
            raise ValueError("Nonfinite or incomplete spectral embedding. Check cell coverage and dimensions.")
        if coords.shape[1] < dimensions:
            notes.append("SnapATAC2 retained %d of %d requested weighted spectral components. The graph uses the returned coordinates." % (coords.shape[1],dimensions))
        snap.pp.knn(data, n_neighbors=args.neighbors, use_rep="X_spectral", method="exact", n_jobs=1,
                    random_state=args.seed, inplace=True)
        # Keep the same evaluation cells at every resolution. Clusters are fitted on all selected cells.
        subset = np.random.RandomState(args.seed).choice(n, 20000, replace=False) if n > 20000 else np.arange(n)
        keys, labels = [], []
        informative = 0
        with (out / "resolutions.tsv").open("w", newline="", encoding="utf8") as stream:
            report = csv.writer(stream, delimiter="\t", lineterminator="\n")
            report.writerow(["resolution","clusters","unassigned","silhouette","silhouette_cells"])
            for resolution in levels:
                key = "leiden_" + str(resolution)
                snap.tl.leiden(data, resolution=resolution, objective_function="modularity", min_cluster_size=args.min_cluster_size,
                               n_iterations=-1, random_state=args.seed, use_leidenalg=False, weighted=True,
                               key_added=key, inplace=True)
                group = np.array(data.obs[key].to_list(), dtype=str)
                keys.append(key)
                labels.append(group)
                mask = group != "-1"
                k = len(set(group[mask]))
                valid = subset[mask[subset]]
                evaluable = 1 < len(set(group[valid])) < len(valid)
                value = float(silhouette_score(coords[valid], group[valid])) if evaluable else None
                if value is None:
                    notes.append("Resolution %s has no estimable silhouette. Inspect cluster sizes and unassigned cells." % resolution)
                if k:
                    informative += 1
                report.writerow([resolution,k,int((~mask).sum()),"NA" if value is None else value,len(valid)])
        with (out / "clusters.tsv").open("w", newline="", encoding="utf8") as stream:
            report = csv.writer(stream, delimiter="\t", lineterminator="\n")
            report.writerow(["barcode",*keys])
            report.writerows(zip(data.obs_names,*labels))
        if not informative:
            notes.append("No cells belong to a retained cluster at any requested resolution. Inspect the minimum cluster size.")
        return {"cells":n,"level":args.level,"selected_features":selected,"tile_size":500,"requested_components":dimensions,"components":int(coords.shape[1]),
                "neighbors":args.neighbors,"neighbor_method":"exact","weighted_leiden":True,"resolutions":levels,
                "min_cluster_size":args.min_cluster_size,"seed":args.seed,"included_chromosomes":active,
                "silhouette_limit":20000}, bool(informative)
    finally:
        data.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    ops = parser.add_subparsers(dest="operation", required=True)
    for name in ("fragments","gene-activity","cluster"):
        p = ops.add_parser(name)
        p.add_argument("--out", type=Path, required=True)
        p.add_argument("--version", choices=["2.4.0"], required=True)
        if name == "fragments":
            p.add_argument("--bam", type=Path, required=True)
            group = p.add_mutually_exclusive_group()
            group.add_argument("--barcode-tag")
            group.add_argument("--barcode-regex")
            p.add_argument("--min-mapq", type=int, default=30)
            p.add_argument("--chunk-size", type=int, default=50000000)
        else:
            p.add_argument("--input", type=Path, required=True)
            p.add_argument("--barcodes", type=Path)
            if name == "gene-activity":
                p.add_argument("--annotation", type=Path, required=True)
            else:
                p.add_argument("--blacklist", type=Path, required=True)
                p.add_argument("--level", type=int, choices=[1,2,3,4], default=1)
                p.add_argument("--components", type=int)
                p.add_argument("--neighbors", type=int, default=50)
                p.add_argument("--min-cluster-size", type=int, default=50)
                p.add_argument("--seed", type=int, default=0)
                p.add_argument("--chromosomes")
                p.add_argument("--resolutions", default=",".join(str(i/10) for i in range(1,21)))
    args = parser.parse_args()
    try:
        import snapatac2 as snap
        actual = metadata.version("snapatac2")
        if actual != args.version:
            raise ImportError("found SnapATAC2 "+actual)
    except (ImportError, OSError) as exc:
        print("SKIP3. Install the verified SnapATAC2 "+args.version+" runtime. "+str(exc),file=sys.stderr)
        return 3
    notes = []
    args.out.mkdir()
    analysis = {"fragments": fragments,"cluster": cluster,"gene-activity": gene_activity}
    try:
        metrics, usable = analysis[args.operation](snap,args,args.out,notes)
    except ImportError as exc:
        print("SKIP3. Install missing dependencies for SnapATAC2 "+args.version+". "+str(exc),file=sys.stderr)
        return 3
    status = "unreportable" if not usable else "completed-with-warnings" if notes else "completed"
    record = dict(metrics, operation=args.operation,version=args.version,status=status,warnings=notes,
                  outputs_sha256={p.name:digest(p) for p in sorted(args.out.iterdir())})
    (args.out/"run.json").write_text(json.dumps(record,indent=2,allow_nan=False)+"\n",encoding="utf8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:
        print("FAIL2. "+type(error).__name__+": "+str(error),file=sys.stderr)
        sys.exit(2)
