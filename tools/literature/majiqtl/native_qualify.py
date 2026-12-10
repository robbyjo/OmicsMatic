"""Compare conditional weighted max-T against the original MAJIQTL calibration.

Run with the original's Python 3.9, SciPy, NumPy and sklearn 0.23.2 environment.
The independently published BLUEPRINT monocyte aggregate is read via an immutable
4 MiB prefix. Its variant beta/SE and nominal P are measured. Predictors and
joint-null correlation in that panel are transparent sensitivity inputs.
"""
import argparse
import csv
import hashlib
import json
import math
import pickle
from pathlib import Path
import subprocess
import sys
import zlib

import numpy as np


SOURCE = "624e75ac6f8a7796b4891bca5e79ae95709314c0"
WINDOW = "5fd229c51e7072864693c7f5dc1a8f5d1a494bd393a324625f2700a248ca1942"
GP = "3e054af878646eaf4b44919e972d4982375aa31c2a7ae3577591bc0e2610eb94"
BLUEPRINT = ("gs://fhs-data/joehanes/omicsmatic/references/rtracklayer-liftover/P201/"
             "1bb7abbc3dad5206/mono_psi_peer_10_all_summary.txt.gz#1796942197138917")
PREFIX = "2b71c94a03554dba26fff172dfb1ac40bb2f3c78c6077e229aa4ceadecc5d76f"
GRID = [0,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5,7.5,10]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def measured(prefix, model, sample):
    if sha(prefix) != PREFIX:
        raise ValueError("BLUEPRINT first 4 MiB do not match the registered bytes")
    content = zlib.decompressobj(31).decompress(prefix.read_bytes())
    genes = {}
    duplicate_rows = 0
    for line in content.splitlines()[:-1]:
        locus, rsid, phenotype, p, beta, _, _, _, se = line.decode().split()
        if rsid == "." or float(se) <= 0 or not math.isfinite(float(beta)):
            continue
        gene = phenotype.split(".")[0]
        events = genes.setdefault(gene, {})
        event = events.setdefault(phenotype, {})
        if locus in event:
            if event[locus][2] != line:
                raise ValueError("Conflicting repeated measured phenotype/variant record")
            duplicate_rows += 1
            continue
        # The public expression event carries a single coordinate; chromosome:position_ref_alt
        # supplies the unique variant key even when an rsID is unavailable or repeated.
        event[locus] = (float(p),float(beta)/float(se),line)
    if duplicate_rows != 62:
        raise ValueError("Unexpected number of byte-identical duplicate source rows")
    panels = {}
    for gene, events in genes.items():
        if len(events) < 2:
            continue
        event_ids = sorted(events)[:3]
        common = sorted(set.intersection(*(set(events[j]) for j in event_ids)))
        if len(common) < 24:
            continue
        # Even spacing spans each released cis interval; no P or beta thresholds.
        index = np.linspace(0,len(common)-1,24,dtype=int)
        loci = [common[k] for k in index]
        keys = [(v,j) for v in loci for j in event_ids]
        positions = [int(v.split("_")[0].split(":")[1]) for v,j in keys]
        anchors = [int(j.split("_")[-1]) for v,j in keys]
        # An external one-anchor sensitivity. The authors' original GP prediction is genuine,
        # and the upstream multi-endpoint MAJIQ junction geometry is not inferred from these IDs.
        x = np.clip((np.array(positions)-anchors)/1e6,-1,2)
        predictions = model.predict(x.reshape(-1,1))
        tests = [(v,j,*events[j][v][:2],float(h)) for (v,j),h in zip(keys,predictions)]
        sv, sj = len(loci),len(event_ids)
        # Known positive definite correlations, not estimated from individual genotypes.
        cov_v = .65**np.abs(np.arange(sv)[:,None]-np.arange(sv))
        cov_j = .35**np.abs(np.arange(sj)[:,None]-np.arange(sj))
        draws = sample(cov_v,cov_j,1000)
        panels[gene] = (tests,draws)
        if len(panels) == 6:
            break
    if len(panels) != 6:
        raise ValueError("Incomplete measured panels")
    return panels


def controls():
    singles = [("v2","j",.25,-3,.8),("v1","j",.25,2,.2)]
    return {
        "equal-P": (singles,np.array([[-1,-3,-4,-2],[0,2,2,3.]],float)[:,None,:]),
        "flat": ([("v","j",1,1,.5)],np.ones((1,1,4))),
        "zero": ([("v","j",0,-5.,.7)],np.zeros((1,1,4))),
        "missing-null": ([("v","j",1,3,.1)],np.array([[[1.,3,np.nan,2]]])),
    }


def write_inputs(directory, panels):
    with (directory/"tests.tsv").open("w") as tests, (directory/"draws.tsv").open("w") as null:
        tw = csv.writer(tests,delimiter="\t",lineterminator="\n")
        nw = csv.writer(null,delimiter="\t",lineterminator="\n")
        tw.writerow(["gene","variant","junction","nominal_p","statistic","gp_prediction"])
        n = next(iter(panels.values()))[1].shape[-1]
        nw.writerow(["gene","variant","junction"]+[f"b{i+1}" for i in range(n)])
        for gene,(records,draws) in panels.items():
            for row in records:
                tw.writerow([gene,*row])
            for row,vector in reversed(list(zip(records,draws.reshape(-1,n)))):
                nw.writerow([gene,*row[:2],*vector])


def compare(directory, panels, find_bounds, args, label):
    directory.mkdir()
    write_inputs(directory,panels)
    out = directory/"packaged"
    command = ["java","-Xmx512m","-jar",str(args.jar),"majiqtl","weighted-test","--tests",
               str(directory/"tests.tsv"),"--null",str(directory/"draws.tsv"),"--out",str(out)]
    subprocess.run(command,check=True,cwd=directory)
    with (out/"genes.tsv").open() as src:
        results = {(r["gene"],float(r["lambda"])):r for r in csv.DictReader(src,delimiter="\t")}
    with (out/"bounds.tsv").open() as src:
        bounds = {(r["gene"],float(r["lambda"]),r["variant"],r["junction"]):r for r in csv.DictReader(src,delimiter="\t")}
    metrics = dict(genes=len(panels),tested_pairs=sum(len(v[0]) for v in panels.values()),
                   source_draws=next(iter(panels.values()))[1].shape[-1],gene_lambda_checks=0,
                   bound_checks=0,max_abs_boundary_error=0.,max_abs_margin_error=0.,max_abs_p_error=0.,
                   zeros=0,missing=0,off_target_volume=0,slopes_changing_p=0,lead_labels_matched=0)
    for gene,(rs,draws) in panels.items():
        tested = np.array([abs(r[3]) for r in rs]).reshape(draws.shape[:-1])
        predictions = np.array([r[4] for r in rs]).reshape(draws.shape[:-1])
        nominal = min((r for r in rs if r[2]<1),key=lambda r:r[2],default=None)
        expected_lead = nominal[:2] if nominal else ("","")
        values = []
        for slope in GRID:
            actual = results.pop((gene,slope))
            if (actual["lead_variant"],actual["lead_junction"]) != expected_lead or float(actual["lead_nominal_p"]) != (nominal[2] if nominal else 1.):
                raise AssertionError("Nominal lead differs")
            metrics["lead_labels_matched"] += 1
            metrics["gene_lambda_checks"] += 1
            if np.isnan(draws).any():
                if actual["status"] != "MISSING_NULL" or actual["sgene_p"] != "NA":
                    raise AssertionError("Source missing-null boundary")
                metrics["missing"] += 1
                continue
            weight = np.exp((1-predictions)*slope)
            critical,maxt = find_bounds(draws,weight,.05)
            observed = np.max(tested-critical)
            null_margin = np.max(np.abs(draws)-critical[:,:,None],axis=(0,1))
            count = int(np.sum(observed<null_margin))
            coverage = np.mean(np.all(np.abs(draws)<=critical[:,:,None],axis=(0,1)))
            p = float(count/len(null_margin))
            volume_status = "OK" if abs(coverage-.95)<=1e-5 else "DISCRETE_VOLUME"
            if int(actual["exceedances"]) != count or float(actual["sgene_p"]) != p or actual["status"] != volume_status or float(actual["calibration_volume"]) != coverage:
                raise AssertionError((label,gene,slope,count,p,coverage,actual))
            np.testing.assert_allclose(float(actual["maxT_quantile"]),maxt,rtol=1e-12,atol=1e-13)
            delta = abs(float(actual["observed_max_margin"])-observed)
            np.testing.assert_allclose(float(actual["observed_max_margin"]),observed,rtol=1e-12,atol=1e-13)
            metrics["max_abs_margin_error"] = max(metrics["max_abs_margin_error"],float(delta))
            metrics["off_target_volume"] += int(volume_status != "OK")
            metrics["zeros"] += int(p==0)
            values.append(p)
            for row,w,b in zip(rs,weight.ravel(),critical.ravel()):
                measured_row = bounds.pop((gene,slope,row[0],row[1]))
                vw,vb = float(measured_row["weight"]),float(measured_row["critical_value"])
                np.testing.assert_allclose([vw,vb],[w,b],rtol=1e-12,atol=1e-13)
                metrics["max_abs_boundary_error"] = max(metrics["max_abs_boundary_error"],float(abs(vb-b)))
                metrics["bound_checks"] += 1
        metrics["slopes_changing_p"] += sum(value != values[0] for value in values[1:])
    if results or bounds:
        raise ValueError("Unmatched packaged records")
    return metrics


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("source","prefix","jar","out"):
        ap.add_argument("--"+key,type=Path,required=True)
    args=ap.parse_args()
    args.jar=args.jar.resolve()
    args.out.mkdir()
    window=args.source/"src/sqtl/cis/window2.py"
    model=args.source/"data/example/input/gp_weight_model.pkl"
    if sha(window)!=WINDOW or sha(model)!=GP:
        raise ValueError("Pinned upstream source and GP model required")
    sys.path.insert(0,str(args.source/"src/sqtl"))
    from cis.window2 import find_bounds,sample_matrix_normal
    with model.open("rb") as f:
        model_obj=pickle.load(f)
    np.random.seed(190031)
    cases={}
    cases["blueprint-monocyte"]=compare(args.out/"measured",measured(args.prefix,model_obj,sample_matrix_normal),find_bounds,args,"blueprint")
    cases["designed"]=compare(args.out/"designed",controls(),find_bounds,args,"designed")
    if cases["blueprint-monocyte"]["slopes_changing_p"]<=0:
        raise AssertionError("Required numerical weighting contrast was not observed")
    report=dict(status="PASS",jar_sha256=sha(args.jar),majiqtl_source_commit=SOURCE,
                original_window2_sha256=WINDOW,original_gp_sha256=GP,blueprint_source=BLUEPRINT,
                blueprint_prefix_bytes=4194304,blueprint_prefix_sha256=PREFIX,matched_draw_seed=190031,
                blueprint_byte_identical_duplicate_source_rows=62,
                cases=cases,scope="Published BLUEPRINT aggregate nominal P and signed beta/SE, original P190 GP on an explicitly bounded single-anchor covariate, fixed positive definite correlation controls and original matrix-t draws. Conditional calibration only; P190 individual-level fits not replayed.")
    (args.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(cases))


if __name__=="__main__":
    main()
