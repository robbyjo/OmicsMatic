# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare deterministic MAGMA ranking with the authors' 74-trait scDRS release.

Figshare 19312583, gene_annotation.zip (MAGMA v1.08 ZSTAT) and gs_file.zip
(magma_10kb_top1000_zscore.74_traits.rv1.gs). No expression data are needed.
"""
import csv
import heapq
import math
from pathlib import Path


K = 1000


def _sets(path):
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(rows, None) != ["TRAIT", "GENESET"]:
            raise ValueError("Expected a scDRS TRAIT and GENESET header")
        for trait, pairs in rows:
            if not trait or trait in result:
                raise ValueError(f"Empty or duplicate trait on line {rows.line_num}")
            genes = {}
            for pair in pairs.split(","):
                symbol, text = pair.rsplit(":", 1)
                value = float(text)
                if not symbol or symbol in genes or not math.isfinite(value):
                    raise ValueError(f"Invalid or duplicate gene and weight in {trait}: {pair}")
                genes[symbol] = value
            if len(genes) != K:
                raise ValueError(f"{trait}: expected {K} distinct weighted genes")
            result[trait] = genes
    if len(result) != 74:
        raise ValueError("Expected 74 traits from the scDRS Figshare revision")
    return result


def traits(reference: Path, target: Path):
    """Write one literal trait per line in release order, without overwriting an input."""
    names = _sets(reference)
    with target.open("x", encoding="utf-8", newline="") as stream:
        stream.write("TRAIT\n")
        for name in names:
            stream.write(name + "\n")


def _matrix(path, names):
    # The first field of each data row is a symbol with no corresponding header.
    scores = {name: {} for name in names}
    genes = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows)
        if len(header) != 257 or any(header.count(n) != 1 for n in names):
            raise ValueError("Unexpected MAGMA release header or ambiguous trait")
        columns = [(header.index(n) + 1, scores[n]) for n in names]
        for row in rows:
            if len(row) != len(header) + 1 or not row[0] or row[0] in genes:
                raise ValueError(f"Invalid MAGMA gene or field count on line {rows.line_num}")
            genes.add(row[0])
            for i, values in columns:
                if row[i] == "NA":
                    continue
                z = float(row[i])
                if not math.isfinite(z):
                    raise ValueError(f"Nonfinite Z at {row[0]} and {header[i-1]}")
                values[row[0]] = z
    if len(genes) != 19427:
        raise ValueError(f"Expected 19427 distinct MAGMA genes, found {len(genes)}")
    return scores, len(genes), len(header)


def _weight(z):
    return float(format(min(10.0, z), ".5g"))


def compare(matrix: Path, reference: Path, generated: Path) -> dict:
    """Check every generated position, then compare with tie-equivalent published selections."""
    published = _sets(reference)
    actual = _sets(generated)
    if list(actual) != sorted(published):
        raise ValueError("Expected the 74 reference traits sorted by name")
    scores, gene_count, trait_count = _matrix(matrix, published)
    summary = {}
    differences = {}
    for trait, original in published.items():
        values = scores[trait]
        computed = actual[trait]
        # nlargest retains insertion order for equal keys. Missing rows were omitted
        # without sorting symbols, so this also checks deterministic tie breaking.
        expected = heapq.nlargest(K, values, key=values.get)
        if list(computed) != expected:
            raise ValueError(f"{trait}: generated genes differ from stable descending raw Z")
        cutoff = values[expected[-1]]
        better = {g for g, z in values.items() if z > cutoff}
        tied = {g for g, z in values.items() if z == cutoff}
        # The released set need not use our tie order, but every higher score is compulsory.
        if not better <= original.keys() <= (better | tied):
            raise ValueError(f"{trait}: published selection differs beyond cutoff ties")
        for source, group in [("generated", computed), ("published", original)]:
            for symbol, weight in group.items():
                if weight != _weight(values[symbol]):
                    raise ValueError(f"{trait}: unexpected {source} weight for {symbol}")
        overlap = computed.keys() & original.keys()
        errors = [computed[g] - original[g] for g in overlap]
        swaps = K - len(overlap)
        if swaps:
            differences[trait] = dict(
                cutoff=cutoff, substitutions=swaps,
                generated_only=sorted(computed.keys() - original.keys()),
                published_only=sorted(original.keys() - computed.keys()),
            )
        summary[trait] = dict(
            missing=gene_count - len(values), cutoff=cutoff, strictly_higher=len(better),
            at_cutoff=len(tied), selected_at_cutoff=K - len(better),
            boundary_tie=len(better) + len(tied) > K, common=len(overlap), substitutions=swaps,
            capped=sum(values[g] > 10 for g in computed),
            max_weight_error=max(map(abs, errors), default=0.0),
            mean_weight_bias=math.fsum(errors) / len(errors) if errors else None,
        )

    def total(key):
        return sum(r[key] for r in summary.values())

    common = total("common")
    bias = math.fsum(r["common"] * r["mean_weight_bias"] for r in summary.values() if r["common"])
    return dict(
        traits=len(summary), genes=gene_count, matrix_traits=trait_count, selected=len(summary) * K,
        missing=total("missing"), capped=total("capped"), common=common,
        substitutions=total("substitutions"), exact_traits=len(summary) - len(differences),
        boundary_ties=total("boundary_tie"), substituted_traits=len(differences),
        max_weight_error=max(r["max_weight_error"] for r in summary.values()),
        mean_weight_bias=bias / common if common else None,
        by_trait=summary, discrepancies=differences,
    )
