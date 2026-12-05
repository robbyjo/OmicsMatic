"""Reconstruct the 43-marker alignment from the six deposited isolate genomes and named outgroup.

Use a private copy of CheckM 1.1.3 on PYTHONPATH, HMMER and Prodigal on PATH,
and the two reference files recorded in the study's source manifest.
"""
import argparse
import gzip
import json
import logging
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace


def prepare(source, work, checkm_package, reference):
    ids = json.loads(reference.read_text())["genomes"]
    if len(ids) != 7:
        raise ValueError("Expected six study isolates and the outgroup")
    work.mkdir(parents=True, exist_ok=False)
    for sub in ("bins", "storage/tree", "genomes", "database/hmms", "database/pfam"):
        (work / sub).mkdir(parents=True, exist_ok=True)
    for name, sub in (("phylo.hmm", "hmms"), ("Pfam-A.hmm.dat", "pfam")):
        shutil.copyfile(source / name, work / "database" / sub / name)
    # CheckM 1.1.3 persists its database setting beside its package source.
    # Give this run its own copy so concurrent reconstructions cannot change one another.
    private_code = work / "original-code"
    shutil.copytree(checkm_package / "checkm", private_code / "checkm",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    sys.path.insert(0, str(private_code))
    from checkm.manifestManager import ManifestManager
    ManifestManager(manType="CheckM").createManifest(str(work / "database"), ".dmanifest")
    cfg = private_code / "checkm/DATA_CONFIG"
    config = json.loads(cfg.read_text())
    config["dataRoot"] = str(work / "database")
    cfg.write_text(json.dumps(config))
    regions = []
    for file, pin in sorted(ids.items()):
        genome = work / "genomes" / (pin["label"] + ".fna")
        with gzip.open(source / file, "rb") as compressed, genome.open("xb") as out:
            shutil.copyfileobj(compressed, out)
        regions.append(str(genome))
    from checkm.defaultValues import DefaultValues as defaults
    from checkm.markerGeneFinder import MarkerGeneFinder
    from checkm.hmmerAligner import HmmerAligner
    from checkm.pplacer import PplacerRunner

    if Path(defaults.PHYLO_HMM_MODELS).resolve() != work / "database/hmms/phylo.hmm":
        raise ValueError("CheckM did not load the private study reference directory")
    # Source tree() calls: original Prodigal ORF calls, marker HMMs, source
    # thresholds, masking, ordered concatenation and gap padding. Stop before
    # placement into CheckM's separate, precomputed genome reference tree.
    finder = MarkerGeneFinder(2)
    models = finder.find(regions, str(work), defaults.HMMER_TABLE_PHYLO_OUT,
                         defaults.HMMER_PHYLO_OUT, defaults.PHYLO_HMM_MODELS,
                         False, False, False)
    if len(models) != len(regions):
        raise RuntimeError("Original marker identification stopped before all genomes were processed. Inspect the worker diagnostics.")
    tree = work / "storage/tree"
    results = HmmerAligner(2).makeAlignmentToPhyloMarkers(
        str(work), defaults.PHYLO_HMM_MODELS, defaults.HMMER_TABLE_PHYLO_OUT,
        models, False, defaults.E_VAL, defaults.LENGTH, False, str(tree))
    # The original concatenation method only reads self.logger. The complete
    # runner's constructor requires pplacer and guppy, neither used in this fit.
    logger = SimpleNamespace(logger=logging.getLogger("CheckM-alignment"))
    combined = PplacerRunner._PplacerRunner__createConcatenatedAlignment(
        logger, regions, results, str(tree))
    marker_files = sorted(tree.glob("*.masked.faa"))
    if len(marker_files) != 43:
        raise ValueError(f"Original extracted {len(marker_files)} aligned markers, expected 43")
    alignment = Path(combined).read_text().splitlines()
    seqs = {}
    for line in alignment:
        if line.startswith(">"):
            label = line[1:].strip()
            if label in seqs:
                raise ValueError("Duplicate concatenation label")
            seqs[label] = ""
        else:
            seqs[label] += line.strip()
    if set(seqs) != {p["label"] for p in ids.values()} or len({len(x) for x in seqs.values()}) != 1:
        raise ValueError("Original marker alignment has unexpected taxa or lengths")
    # Select stable and explicit taxon order independent of Python set iteration.
    with (work / "seven-taxa.faa").open("x") as out:
        for label in sorted(seqs):
            out.write(">" + label + "\n" + seqs[label] + "\n")
    per_marker = {f.name: sorted(x.split("&&")[0][1:] for x in f.read_text().splitlines()
                                 if x.startswith(">")) for f in marker_files}
    evidence = {"marker_count": len(per_marker), "taxa": sorted(seqs),
                "columns": len(next(iter(seqs.values()))),
                "marker_presence": per_marker,
                "calling": "CheckM 1.1.3 from original assembled nucleotides",
                "gap_padding": "CheckM original concatenation of missing markers"}
    (work / "marker-verification.json").write_text(json.dumps(evidence, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--checkm-source", type=Path, required=True)
    p.add_argument("--reference-manifest", type=Path, required=True)
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO)
    prepare(a.sources.resolve(), a.work.resolve(), a.checkm_source.resolve(), a.reference_manifest.resolve())
