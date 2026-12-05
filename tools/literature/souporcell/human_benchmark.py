"""Compare complete public-input count and donor software outputs. Export only aggregate diagnostics."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import permutations
import json
from pathlib import Path
import re

from hipsci_mixture import read_matrix

SHA = "522f2c3be3814f54afe7d7d0729113f480adee9cd2d38c57899e3a6e535ff28e"
COUNT_FILES = ("alt.mtx","ref.mtx","barcodes.tsv","variants.tsv")
FIT_FILES = ("clusters_tmp.tsv","clusters.tsv")
STATES = ("singlet","doublet","unassigned")


def records(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def exact(left, right, files):
    checks = {name:(left/name).read_bytes() == (right/name).read_bytes() for name in files}
    if not all(checks.values()):
        raise ValueError(f"Different output content in {left.name} and {right.name}: {checks}")
    return checks


def counts(root, group):
    data = root / group
    source = data / ("count" if group == "mixture" else "direct-count")
    summary = {}
    if group != "mixture":
        summary["all_four_direct_and_packaged_files_byte_identical"] = exact(source, data/"cli-count/results", COUNT_FILES)
    dims, ref = read_matrix(source/"ref.mtx")
    dims_alt, alt = read_matrix(source/"alt.mtx")
    names = (source/"barcodes.tsv").read_text().splitlines()
    if (dims != dims_alt or len(set(names)) != len(names) or len(names) != dims[1]
            or any(r[:2] != a[:2] for r,a in zip(ref,alt))):
        raise ValueError("Unpaired VarTrix inputs or cell label axes")
    positions = {k[:2] for k in ref}
    if len(positions) != len(ref):
        raise ValueError("Repeated locus/cell coordinate")
    sites = {i for (i,j,a),(_,_,b) in zip(ref,alt) if a+b>0}
    covered = {j for (i,j,a),(_,_,b) in zip(ref,alt) if a+b>0}
    summary.update({"loci":dims[0],"barcodes":dims[1],"paired_coordinates":dims[2],
                    "barcodes_with_allele_coverage":len(covered),"loci_with_allele_coverage":len(sites)})
    return source, names, summary


def truth(root, group):
    if group == "pbmc":
        rows = records(root/"demuxlet/panel.original.tsv")
        def target(call):
            fields = call.split("-")
            if fields[0] == "SNG":
                return "singlet", (fields[1],)
            if fields[0] == "DBL":
                return "doublet", tuple(sorted(fields[1:3]))
            if fields[0] == "AMB":
                return "unassigned", ()
            raise ValueError("Unknown reference category")
        return {r["barcode"]:target(r["original_call"]) for r in rows}
    path = ("hipsci/selected" if group == "hipsci" else "mixture/count")+"/source-truth.tsv"
    rows = list(records(root/path))
    donors = tuple(sorted({r["source_line"] for r in rows} - {"mixed"}))
    return {r["barcode"]: (("doublet",donors) if r["source_line"]=="mixed" else ("singlet",(r["source_line"],)))
            for r in rows}


def evaluate(dest, labeled, names):
    probs = list(records(dest/"clusters.tsv"))
    with (dest/"clusters_tmp.tsv").open() as f:
        raw = list(csv.reader(f, delimiter="\t"))
    if [r[0] for r in raw] != names or [r["barcode"] for r in probs] != names or set(labeled) != set(names):
        raise ValueError("Single-cell axes or order differ")
    k = len(raw[0])-2
    donors = sorted({who[0] for category,who in labeled.values() if category=="singlet"})
    if len(donors) != k or any(len(r) != k+2 for r in raw):
        raise ValueError("Mismatch between source reference and fitted cluster count")
    predictions = dict(zip(names,probs))
    winners = {r[0]:int(r[1]) for r in raw}
    calibration = set()
    for donor in donors:
        tagged = [b for b in names if labeled[b] == ("singlet",(donor,))]
        tagged.sort(key=lambda b: hashlib.sha256(("calibration\t"+b).encode()).digest())
        calibration.update(tagged[:len(tagged)//2])
    maps = list(permutations(donors))
    def score(mapping):
        return sum(mapping[winners[b]] == labeled[b][1][0] for b in calibration)
    best = max(map(score,maps))
    best_maps = [m for m in maps if score(m) == best]
    evaluation = [b for b in names if b not in calibration and labeled[b][0] == "singlet"]
    accepted = [b for b in evaluation if predictions[b]["status"] == "singlet"]
    pairs = [b for b in names if labeled[b][0] == "doublet"]
    called_pairs = [b for b in pairs if predictions[b]["status"] == "doublet"]
    cross = Counter((p["status"], labeled[p["barcode"]][0]) for p in probs)
    def bounds(scores):
        values=list(scores)
        return [min(values),max(values)]
    def pair_match(b,m):
        ids = re.split("[/,]", predictions[b]["assignment"])
        return tuple(sorted(m[int(i)] for i in ids)) == labeled[b][1]
    return {"all_rows":len(names),"reference_singlets":sum(v[0]=="singlet" for v in labeled.values()),
            "all_cross_table_rows_tool_columns_reference":{
                s:{t:cross[s,t] for t in STATES} for s in STATES},
            "calibration_singlets":len(calibration),"calibration_best_raw_winner_matches":best,
            "number_of_equally_best_cluster_label_maps":len(best_maps),
            "held_out_reference_singlets":len(evaluation),"held_out_called_singlets":len(accepted),
            "held_out_raw_winner_donor_matches_range":bounds(sum(m[winners[b]]==labeled[b][1][0] for b in evaluation) for m in best_maps),
            "held_out_called_singlet_donor_matches_range":bounds(sum(m[int(predictions[b]["assignment"])]==labeled[b][1][0] for b in accepted) for m in best_maps),
            "reference_doublets":len(pairs),"reference_doublets_called_doublet":len(called_pairs),
            "correct_donor_pair_on_called_reference_doublets_range":bounds(sum(pair_match(b,m) for b in called_pairs) for m in best_maps)}


def compare(root, group):
    data = root/group
    _, names, summary = counts(root,group)
    labeled=truth(root,group)
    ten=data/"repeats/direct-1"
    four=data/"direct-four"
    summary["pipeline_10_10"]={"original_vs_packaged":exact(ten,data/"cli-assign/results",FIT_FILES),
        "loci_used":loci(ten),"assessment":evaluate(ten,labeled,names)}
    summary["standalone_4_4"]={"original_vs_packaged":exact(four,data/"packaged-four/results",FIT_FILES),
        "loci_used":loci(four),"assessment":evaluate(four,labeled,names)}
    for i in range(1,5):
        exact(ten,data/f"repeats/direct-{i}",FIT_FILES)
        exact(ten,data/f"repeats/packaged-{i}/results",FIT_FILES)
    initial = data/"direct-fit"
    identical_original=exact(initial,ten if group=="mixture" else four,FIT_FILES)
    fixed=initial/"clusters.tsv"
    if not all((data/f"repeats/fixed-{i}.tsv").read_bytes() == fixed.read_bytes() for i in range(1,5)):
        raise ValueError("Fixed-clustering troublet outputs differ")
    summary["repeats"]={"new_independent_source_10_10_runs":4,"new_packaged_10_10_runs":4,
        "all_both_tables_byte_identical":True,"fixed_clustering_troublet_repeats":4,
        "all_fixed_troublet_tables_byte_identical":True,
        "fixed_clustering_thresholds":10 if group=="mixture" else 4,
        "initial_source_tables_match_explicit_thresholds":identical_original}
    return summary


def loci(d):
    result=re.search(r"^total loci used (\d+)$",(d/"souporcell.log").read_text(),re.M)
    if not result:
        raise ValueError("Missing upstream locus count")
    return int(result[1])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study_root",type=Path)
    p.add_argument("aggregate_summary",type=Path)
    a=p.parse_args()
    if sha(a.study_root/"final.jar")!=SHA:
        raise ValueError("Unexpected packaged software identity")
    out={"operation":"souporcell count and assign on two published human reference sources",
         "jar_sha256":SHA,"souporcell_tag":"2.5","vartrix_version":"1.1.22",
         "souporcell_commit":"12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e",
         "settings":{"seed":117,"restarts":100,"assignment_threads":1,"vartrix_threads":2,"vartrix_mapq":30,"vartrix_umi":True},
         "label_mapping":"Maximum raw-winner agreement on a fixed SHA256 half of reference singlets per donor; evaluation reserves all remaining reference singlets and all reference doublets. Ties give min/max.",
         "pbmc_reference":"Published full-data demuxlet genotype-guided calls; comparator rather than experimental truth",
         "hipsci_reference":"Two separately sequenced human iPSC culture preparations; physical source known, physical droplet multiplicity unknown",
         "mixture_reference":"192 unchanged observed profiles and 32 computational sums of distinct measured donor profiles; heterotypic pair membership known",
         "cohorts":{g:compare(a.study_root,g) for g in ("pbmc","hipsci","mixture")}}
    a.aggregate_summary.write_text(json.dumps(out,indent=2)+"\n")
