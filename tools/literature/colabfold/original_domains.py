"""Verify the complete output of the 496-residue public JAG1–NOTCH2 domain prediction."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import statistics


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","msa","jar","release","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    audit=json.loads((a.results/"original-result.json").read_text())
    if audit["input_sha256"]!=digest(a.msa) or audit["predicted_models"]!=1:
        raise ValueError("Input provenance or model count differs.")
    for f, info in audit["products"].items():
        path=a.results/f
        if path.stat().st_size!=info["bytes"] or digest(path)!=info["sha256"]:
            raise ValueError("Changed upstream artifact: "+f)
    seqs=json.loads(a.release.read_text())["targets"]
    chains=[seqs["JAG1"]["sequence"][33:334],seqs["NOTCH2"]["sequence"][297:492]]
    sizes=list(map(len,chains))
    lines=a.msa.read_text().splitlines()
    if lines[0]!=f"#{sizes[0]},{sizes[1]}\t1,1" or lines[2]!="".join(chains):
        raise ValueError("MSA query disagrees with public domain boundaries.")
    nr=sum(l.startswith(">") for l in lines)
    score=json.loads(next(a.results.glob("*_scores_rank_*.json")).read_text())
    all_pae=json.loads(next(a.results.glob("*_predicted_aligned_error_v1.json")).read_text())
    reported=all_pae["predicted_aligned_error"]
    pae=score["pae"]
    length=sum(sizes)
    if pae!=reported or len(pae)!=length or any(len(row)!=length for row in pae):
        raise ValueError("The two full upstream aligned-error matrices disagree.")
    if any(not math.isfinite(x) or x<0 for row in pae for x in row):
        raise ValueError("Nonfinite or negative distance in aligned-error matrix.")
    residues=dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
                      "ARNDCQEGHILKMFPSTWYV"))
    pdb=next(a.results.glob("*_unrelaxed_rank_*.pdb"))
    labels={}; bfactors=[]; n=0
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM  "):
            n+=1
            if line[12:16].strip()=="CA":
                labels.setdefault(line[21],[]).append(residues[line[17:20]])
                bfactors.append(float(line[60:66]))
    if ["".join(v) for v in labels.values()] != chains or len(bfactors)!=length:
        raise ValueError("PDB chains differ from the original domain queries.")
    dev=max(abs(s-y) for s,y in zip(score["plddt"],bfactors))
    if dev>.011:
        raise ValueError("Coordinate-file confidence differs beyond serialized precision.")
    log=(a.results/"log.txt").read_text()
    measured=re.search(r"took ([\d.]+)s \(1 recycles\)",log)
    if not measured or "Setting max_seq=8, max_extra_seq=16" not in log:
        raise ValueError("Missing measured source-model completion or expected alignment tensor dimensions.")
    report={"status":"PASS","jar_sha256":digest(a.jar),"original_version":audit["version"],
            "native_target_ranges_1based_closed":{"JAG1_P78504":[34,334],"NOTCH2_Q04721":[298,492]},
            "input_a3m_sha256":digest(a.msa),"input_a3m_bytes":a.msa.stat().st_size,"input_a3m_rows":nr,
            "query_lengths":sizes,"residues":length,"chains":len(labels),"atoms":n,"original_complete_products":len(audit["products"]),
            "score_json_sha256":digest(next(a.results.glob("*_scores_rank_*.json"))),"unrelaxed_pdb_sha256":digest(pdb),
            "model":audit["model_type"],"models":1,"seed":0,"recycles":1,"model_seconds":float(measured.group(1)),
            "max_seq":8,"max_extra_seq":16,"templates":False,"computed_on":"CPU",
            "pae_cells":length*length,"two_original_pae_representations_equal":True,
            "coordinate_vs_score_maximum_plddt_difference":dev,"mean_plddt":statistics.mean(score["plddt"]),
            "mean_plddt_per_chain":[statistics.mean(score["plddt"][:sizes[0]]),statistics.mean(score["plddt"][sizes[0]:])],
            "mean_pae_angstrom":statistics.mean(x for row in pae for x in row),"ptm":score["ptm"],"iptm":score["iptm"],
            "historical_scope":"Independent single-model inference on documented reference-based domain bounds and a fresh public MMseqs2 alignment. The authors' historical alignment, exact construct boundaries, seeds and model archive were not recovered."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
