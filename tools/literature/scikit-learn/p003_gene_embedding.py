"""Measure local class composition in P003 HFFc6 t-SNE fits using the independently reconstructed gene lists."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.spatial import cKDTree

K = (10, 30, 80)
VERSIONS = ("1.1.3", "1.3.2", "1.7.1")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def neighborhoods(points):
    """Exact Euclidean kNN; count each other locus once, and break distance ties by row order."""
    maximum = max(K)
    if len(points) <= maximum + 2 or not np.isfinite(points).all():
        raise ValueError("Insufficient finite coordinates for k=80")
    tree = cKDTree(points)
    _, candidates = tree.query(points, k=maximum + 2, eps=0, workers=1)
    result = np.empty((len(points), maximum), dtype=np.int32)
    boundary_ties = 0
    for i, row in enumerate(candidates):
        row = row[row != i]
        delta = points[row] - points[i]
        d2 = np.sum(delta * delta, axis=1)
        sort = np.lexsort((row, d2))
        if d2[sort[maximum - 1]] == d2[sort[-1]]:
            # Query every point at the boundary before applying the sample-order tie break.
            boundary_ties += 1
            radius = np.nextafter(np.sqrt(d2[sort[-1]]), np.inf)
            row = np.array(tree.query_ball_point(points[i], radius), dtype=np.int32)
            row = row[row != i]
            delta = points[row] - points[i]
            sort = np.lexsort((row, np.sum(delta * delta, axis=1)))
        result[i] = row[sort[:maximum]]
    # Verify fixed index loci against direct exhaustive distance ranking, including source-order ties.
    indices = np.arange(len(points))
    for i in np.linspace(0, len(points) - 1, 17, dtype=int):
        delta = points - points[i]
        d2 = np.sum(delta * delta, axis=1)
        d2[i] = np.inf
        exact = np.lexsort((indices, d2))[:maximum]
        if not np.array_equal(result[i], exact):
            raise ValueError("Neighbor index differs from the independent exhaustive ranking")
    return result, boundary_ties


def measure(neighbors, weights, eligible):
    """Weight index loci by genes (or uniformly); neighbors are always distinct equally weighted loci."""
    weight = weights.astype(float)
    if weight.sum() == 0:
        raise ValueError("Class has no eligible index observations")
    baseline = (np.sum(eligible) - eligible.astype(int)) / (len(eligible) - 1)
    return dict(other_loci_prevalence=float(np.average(baseline, weights=weight)),
                local_fraction={str(k):float(np.average(eligible[neighbors[:, :k]].mean(axis=1), weights=weight))
                                for k in K})


def source(study):
    filenames = ["HFFc6-loci.tsv", "HFFc6-reconstructed-classes.tsv", "HFFc6-reconstructed-expression.tsv",
                 "HFFc6-author-unlabelled-gene-regions.tsv", "P003-STUDY-GENE-COMPARISON.json"]
    paths = {name:study/name for name in filenames}
    hashes = {name:sha(path) for name,path in paths.items()}
    gene_comparison = json.loads(paths[filenames[-1]].read_bytes())
    for name in filenames[1:4]:
        if gene_comparison["products"][name]["sha256"] != hashes[name]:
            raise ValueError("Gene source was changed: " + name)
    locus_rows, gene_rows, expression_rows, unnamed_rows = (read(paths[name]) for name in filenames[:4])
    loci = [row["id"] for row in locus_rows]
    domain = [row["id"] for row in locus_rows if row["domain"] == "domain"]
    if (len(loci), len(set(loci)), len(domain)) != (15453, 15453, 13896):
        raise ValueError("Unexpected HFFc6 locus universe")
    index = {locus:i for i,locus in enumerate(domain)}
    class_n = np.zeros((len(domain),2), dtype=int)
    hk_n = np.zeros_like(class_n)
    expr_n = np.zeros_like(class_n)
    unlisted = np.zeros(len(domain), dtype=bool)
    genes = {}
    for row in gene_rows:
        gene = row["gene"]
        if gene in genes or not gene or row["group"] not in ("I","II") or row["housekeeping"] not in ("0","1"):
            raise ValueError("Invalid primary gene membership")
        genes[gene] = row
        i = index[row["sample"]]
        group = ("I","II").index(row["group"])
        class_n[i,group] += 1
        hk_n[i,group] += int(row["housekeeping"])
    if ((class_n > 0).sum(axis=1) > 1).any():
        raise ValueError("High and low SAF labels assigned to the same genomic locus")
    seen = set()
    for row in expression_rows:
        gene = row["gene"]
        if gene in seen or not gene:
            raise ValueError("Repeated or empty expression gene")
        seen.add(gene)
        if gene in genes and (row["expression"] != "high" or row["sample"] != genes[gene]["sample"]
                              or row["housekeeping"] != genes[gene]["housekeeping"]):
            raise ValueError("Primary gene differs from mapped expression data")
        expr_n[index[row["sample"]],("high","low").index(row["expression"])] += 1
    if not genes.keys() <= seen:
        raise ValueError("Primary genes missing from mapped expression data")
    for row in unnamed_rows:
        i = index[row["sample"]]
        if unlisted[i] or np.any(expr_n[i]):
            raise ValueError("Region marked unlisted also has an expression label or is duplicated")
        unlisted[i] = True
    return loci, domain, class_n, hk_n, expr_n, unlisted, hashes, gene_comparison


def fig4f(points, class_n, hk_n):
    labeled = np.sum(class_n, axis=1) > 0
    neighbors, ties = neighborhoods(points[labeled])
    counts = class_n[labeled]
    hk = hk_n[labeled]
    groups = {}
    for col,name in enumerate(("I","II")):
        member = counts[:,col] > 0
        groups[name] = dict(
            gene_weighted=measure(neighbors, counts[:,col], member),
            locus_weighted=measure(neighbors, member, member),
            housekeeping_gene_weighted=measure(neighbors, hk[:,col], member))
    return dict(labeled_loci=len(neighbors), neighborhoods_requiring_expanded_80th_distance_search=ties, groups=groups)


def ed6m(points, expr_n, unlisted):
    neighbors, ties = neighborhoods(points)
    names = ("high_expression","low_expression","without_author_listed_gene")
    weights = (expr_n[:,0], expr_n[:,1], unlisted)
    rows = {}
    for name,query_weights in zip(names,weights):
        rows[name] = {other:measure(neighbors, query_weights, endpoint > 0) for other, endpoint in zip(names,weights)}
    return dict(domain_loci=len(neighbors), neighborhoods_requiring_expanded_80th_distance_search=ties,
                query_category_to_neighbor_category=rows)


def compare(study, fits):
    loci, domain, cls, hk, expr, unlisted, hashes, comparison = source(study)
    group_counts = {}
    for i,name in enumerate(("I","II")):
        printed = comparison["published_Fig4f_" + ("high" if i == 0 else "low") + "_SAF_genes_and_housekeeping"]
        group_counts[name] = dict(genes=int(cls[:,i].sum()), housekeeping=int(hk[:,i].sum()),
                                  distinct_loci=int(np.count_nonzero(cls[:,i])), printed_genes=printed[0],
                                  printed_housekeeping=printed[1])
    result = dict(
        study_doi="10.1038/s41586-025-09890-3",
        source_reconstruction="Five available HFF expression libraries, GENCODE v29 nonoverlapping exon lengths and author gene-to-domain region assignments. Group I and II use the upper and lower genome-wide SAF quartiles among reconstructed high-expression genes.",
        interpretation="Descriptive local composition of refitted embeddings. SAF and the speckle-distance input measure related features. The authors’ per-locus embedding coordinates, expression ranks and plotted gene memberships were unavailable for direct figure-level replication.",
        figures=dict(Fig4f="Neighbors are restricted to the distinct high-expression group I/II loci. Each query gene has unit weight in the gene-weighted estimate; co-located genes have the same neighbor list. The housekeeping subset uses the full labeled neighbor set.",
                     ED6m="All 13,896 deposited domain regions are candidate neighbors. Query high/low expression is weighted by mapped gene count; each region without an author-listed gene has unit weight. A neighbor counts once per category present. High- and low-expression genes may share a region; an unlisted gene field describes the deposited source table."),
        baseline="Expected category fraction in a uniformly drawn different candidate locus, averaged with the same query weights. The query locus and all genes there are excluded from every neighbor list. This background is descriptive and makes no spatial independence assumption.",
        fit_sensitivity="Genome-wide fits and domain refits are scored on the identical labeled domain loci. Only the observations used to fit the coordinates differ.",
        neighbors=list(K), exhaustive_neighbor_checks_per_fit_and_candidate_universe=17, distance="Euclidean in two embedding dimensions", ties="Earlier eligible source row wins an equal-distance tie.",
        software=dict(numpy=np.__version__, scipy=scipy.__version__, script_sha256=sha(Path(__file__))), inputs_sha256=hashes, groups=group_counts,
        expression=dict(high_genes=int(expr[:,0].sum()), low_genes=int(expr[:,1].sum()),
                        high_loci=int(np.count_nonzero(expr[:,0])), low_loci=int(np.count_nonzero(expr[:,1])),
                        loci_with_high_and_low=int(np.sum((expr[:,0]>0) & (expr[:,1]>0))),
                        regions_without_author_listed_gene=int(np.count_nonzero(unlisted))), fits={})
    for universe,engine,version,filename in fits:
        if universe not in ("genome","domain") or engine not in ("java","original") or version not in VERSIONS:
            raise ValueError("Invalid fit identity")
        name = f"{universe}-{engine}-{version}"
        if name in result["fits"]:
            raise ValueError("Repeated fit " + name)
        path = Path(filename)
        rows = read(path)
        expected = loci if universe == "genome" else domain
        if [row["sample"] for row in rows] != expected:
            raise ValueError("Embedding row order or universe changed: " + str(path))
        coords = np.array([[float(r["TSNE1"]),float(r["TSNE2"])] for r in rows])
        if universe == "genome":
            positions = {locus:i for i,locus in enumerate(loci)}
            coords = coords[[positions[locus] for locus in domain]]
        result["fits"][name] = dict(embedding_sha256=sha(path), fitted_loci=len(rows),
                                    fig4f=fig4f(coords,cls,hk), ed6m=ed6m(coords,expr,unlisted))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", required=True, type=Path, help="Prepared P003 study and gene reconstruction directory")
    p.add_argument("--fit", nargs=4, action="append", required=True, metavar=("genome|domain","java|original","VERSION","TSV"))
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    result = compare(args.study, args.fit)
    with args.out.open("x", encoding="utf-8") as fp:
        json.dump(result, fp, indent=2, allow_nan=False)
        fp.write("\n")
