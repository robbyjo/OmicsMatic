"""Independent P234 QTL graph audit and synthetic Whole Blood effects.

Only the credible sets and colocalizations are observed. The generated VEP,
TAD and effect-size values exercise the enrichment code, not study biology.
"""

import codecs
import csv
import hashlib
import math
import tarfile
from collections import defaultdict
from pathlib import Path


# Published SuSiE archive, (credible sets, distinct set-variant pairs).
_COUNTS = {
    "Cells_Cultured_fibroblasts": (3123, 62593),
    "Adipose_Visceral_Omentum": (1877, 51301),
    "Skin_Sun_Exposed_Lower_leg": (3362, 82695),
    "Esophagus_Muscularis": (2137, 57864),
    "Esophagus_Mucosa": (2649, 78111),
    "Lung": (2191, 57478),
    "Muscle_Skeletal": (2998, 69391),
    "Thyroid": (4066, 88740),
    "Nerve_Tibial": (3310, 75470),
    "Artery_Tibial": (3029, 78369),
    "Skin_Not_Sun_Exposed_Suprapubic": (2471, 62101),
    "Adipose_Subcutaneous": (2879, 66865),
    "Whole_Blood": (3223, 68250),
}
_SUSIE = "cluster_id qtl_type phenotype_id variant_id cs_id pip".split()
_PAIRS = ("phenotype_1_id cs_idx1 hit1 phenotype_2_id cs_idx2 hit2 "
          "PP.H0 PP.H1 PP.H2 PP.H3 PP.H4").split()
_AUDIT = "tissue signal_id cs_phenotype_id cluster_id variants pip_sum".split()
_EFFECTS = ("tissue phenotype_id cs_id variant_id egene_id vep_info "
            "qtl_in_tad log2_aFC").split()


def _reader(lines, header, source):
    reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
    if reader.fieldnames != header:
        raise ValueError(f"{source}: expected {header}, found {reader.fieldnames}")
    return reader


def _tables(path, kind, header):
    expected = {f"{kind}/{t}.{kind}.txt": t for t in _COUNTS}
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            if member.isdir():
                continue
            tissue = expected.pop(member.name, None)
            if tissue is None or not member.isfile():
                raise ValueError(f"{path}: unexpected or duplicate member {member.name}")
            with archive.extractfile(member) as stream:
                yield tissue, _reader(codecs.iterdecode(stream, "utf-8-sig"), header, member.name)
    if expected:
        raise ValueError(f"{path}: missing {sorted(expected)}")


def _cs(phenotype, index):
    number = int(index)
    if number <= 0 or not phenotype:
        raise ValueError(f"Invalid credible set {phenotype!r} / {index!r}")
    return f"{phenotype}_cs_{number}"


def _adjacency(rows):
    edges = defaultdict(set)
    for row in rows:
        pp = float(row["PP.H4"])
        if not 0 <= pp <= 1:
            raise ValueError(f"Invalid PP.H4 {pp}")
        if pp > 0.75:
            a = _cs(row["phenotype_1_id"], row["cs_idx1"])
            b = _cs(row["phenotype_2_id"], row["cs_idx2"])
            edges[a].add(b)
            edges[b].add(a)
    return edges


def _components(nodes, edges):
    unseen = set(nodes)
    if edges.keys() - unseen:
        raise ValueError("Colocalization has a passing endpoint absent from SuSiE")
    while unseen:
        root = unseen.pop()
        members = {root}
        stack = [root]
        while stack:
            node = stack.pop()
            for neighbor in edges.get(node, ()):
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    members.add(neighbor)
                    stack.append(neighbor)
        yield members


def _check_tissue(tissue, rows, edges, reported):
    clusters = {}
    pips = defaultdict(dict)
    for row in rows:
        key = _cs(row["phenotype_id"], row["cs_id"])
        variant, pip = row["variant_id"], float(row["pip"])
        if not variant or variant in pips[key] or not 0 <= pip <= 1:
            raise ValueError(f"{tissue} {key}: duplicate or invalid variant/PIP {variant} {pip}")
        if clusters.setdefault(key, row["cluster_id"]) != row["cluster_id"]:
            raise ValueError(f"{tissue} {key}: inconsistent cluster")
        pips[key][variant] = pip

    n_variants = sum(map(len, pips.values()))
    if (len(pips), n_variants) != _COUNTS[tissue]:
        raise ValueError(f"{tissue}: source counts differ from the published archive")
    if pips.keys() != reported.keys():
        raise ValueError(f"{tissue}: credible set IDs differ, "
                         f"missing {sorted(pips.keys() - reported.keys())[:3]}, "
                         f"extra {sorted(reported.keys() - pips.keys())[:3]}")
    signals = 0
    max_delta = 0.0
    for component in _components(pips, edges):
        signals += 1
        for key in component:
            observed = reported[key]
            members = observed["signal_id"].split("-")
            if len(members) != len(component) or set(members) != component:
                raise ValueError(f"{tissue} {key}: signal membership differs")
            if observed["cluster_id"] != clusters[key]:
                raise ValueError(f"{tissue} {key}: cluster differs")
            if int(observed["variants"]) != len(pips[key]):
                raise ValueError(f"{tissue} {key}: variant count differs")
            delta = abs(float(observed["pip_sum"]) - math.fsum(pips[key].values()))
            if not math.isfinite(delta) or delta > 1e-10:
                raise ValueError(f"{tissue} {key}: PIP sum delta {delta}")
            max_delta = max(max_delta, delta)
    return dict(sets=len(pips), signals=signals, variants=n_variants,
                max_pip_sum_delta=max_delta)


def audit(susie_archive: Path, pairs_archive: Path, audit_tsv: Path) -> dict:
    """Check every credible-sets.tsv row. Variants are counted once per set."""
    reported = defaultdict(dict)
    with audit_tsv.open(encoding="utf-8-sig", newline="") as stream:
        for row in _reader(stream, _AUDIT, audit_tsv):
            tissue, key = row["tissue"], row["cs_phenotype_id"]
            if None in row or None in row.values() or key in reported[tissue]:
                raise ValueError(f"{tissue} {key}: malformed or duplicate audit row")
            reported[tissue][key] = row
    if reported.keys() != _COUNTS.keys():
        raise ValueError(f"{audit_tsv}: unexpected tissue coverage {sorted(reported)}")

    graphs = {t: _adjacency(rows) for t, rows in
              _tables(pairs_archive, "pair_colocalizations", _PAIRS)}
    results = {}
    for tissue, rows in _tables(susie_archive, "susie", _SUSIE):
        results[tissue] = _check_tissue(tissue, rows, graphs.pop(tissue), reported.pop(tissue))
    totals = {k: sum(r[k] for r in results.values()) for k in ("sets", "signals", "variants")}
    return dict(tissues=len(results), **totals, by_tissue=results,
                max_pip_sum_delta=max(r["max_pip_sum_delta"] for r in results.values()))


def _digest(*fields):
    return hashlib.sha256("\0".join(fields).encode("utf-8")).digest()


def _annotation(variant, genes):
    # Separate bytes for independent regulatory flags and TAD membership.
    bits = _digest("Whole_Blood", variant)
    effects = []
    for i, label in enumerate(("promoter", "enhancer", "CTCF_binding_site")):
        if bits[i] < 128:
            effects.append(f"A|regulatory_region_variant|MODIFIER|||RegulatoryFeature|{label}")
    for gene in sorted(genes):
        flags = _digest("Whole_Blood", variant, gene)
        for i, term in enumerate(("splice_donor_variant", "stop_gained")):
            if flags[i] < 80:
                effects.append(f"A|{term}|HIGH|.|{gene}")
    return "CSQ=" + (",".join(effects) or "A|intergenic_variant|."), int(bits[3] < 128)


def _afc(variant, gene):
    bits = _digest("log2_aFC", "Whole_Blood", variant, gene)
    magnitude = 1 + int.from_bytes(bits[1:5], "big") % 1_000_000
    return f"{(-1 if bits[0] & 1 else 1) * magnitude / 1_000_000:.6f}"


def control(susie_archive: Path, target: Path) -> dict:
    """Write one synthetic record per Whole_Blood set, variant and cluster gene."""
    tissue = "Whole_Blood"
    records = []
    sets = set()
    genes_by_variant = defaultdict(set)
    for name, rows in _tables(susie_archive, "susie", _SUSIE):
        if name != tissue:
            continue
        for row in rows:
            phenotype, index, variant = row["phenotype_id"], row["cs_id"], row["variant_id"]
            sets.add(_cs(phenotype, index))
            genes = row["cluster_id"].split("_")
            genes_by_variant[variant].update(g.split(".")[0] for g in genes)
            records.append((phenotype, index, variant, genes))
    if (len(sets), len(records)) != _COUNTS[tissue]:
        raise ValueError("Whole_Blood: source counts differ from the published archive")
    annotations = {v: _annotation(v, genes) for v, genes in genes_by_variant.items()}
    count = 0
    with target.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(_EFFECTS)
        for phenotype, index, variant, genes in records:
            vep, tad = annotations[variant]
            for gene in genes:
                writer.writerow((tissue, phenotype, index, variant, gene, vep, tad,
                                 _afc(variant, gene)))
                count += 1
    return dict(tissue=tissue, sets=len(sets), variants=len(annotations),
                susie_rows=len(records), rows=count)
