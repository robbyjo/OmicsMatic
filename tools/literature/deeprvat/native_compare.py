"""Compare native scores with the original released models using the same exported annotation tensors."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch
from deeprvat.deeprvat.associate import get_burden, load_models
from verify_cpu import sha, verified_assets

ARCHIVE = "ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7"
WEIGHTS = "991797fcafdde27064bb89386352d33b685bf9dc6d872ec2bbe4b3439f13c387"
RTOL, ATOL = 2e-5, 2e-6


def original_models(assets):
    config, paths = verified_assets(assets)
    grouped = load_models(config, tuple(paths), device=torch.device("cpu"))
    counts = [len(grouped["repeat_"+str(i)]) for i in range(30)]
    assert counts == [1,11,11]+[1]*27
    first = [grouped["repeat_"+str(i)][0] for i in range(30)]
    h = hashlib.sha256()
    for model in first:
        tensors = model.state_dict()
        for stem, depth in (("phi",2),("rho",3)):
            for layer in range(depth):
                for field in ("weight","bias"):
                    value = tensors[f"{stem}.{stem}_linear_{layer}.{field}"].detach().cpu().numpy()
                    assert value.dtype == np.float32
                    h.update(value.astype("<f4",copy=False).tobytes(order="C"))
    assert h.hexdigest() == WEIGHTS
    reverse = [i for i,m in enumerate(first) if m.reverse]
    assert reverse == [1,5,6,7,12,16,20,23,25,27]
    return grouped, first


def read_axis(path, name):
    with path.open(encoding="utf-8",newline="") as f:
        rows=csv.reader(f,delimiter="\t")
        assert next(rows)==[name]
        labels=[row[0] for row in rows]
    assert labels and len(labels)==len(set(labels))
    return labels


def metric(new, old):
    a,b=np.asarray(new,dtype=np.float64),np.asarray(old,dtype=np.float64)
    assert a.shape==b.shape
    ok=np.isclose(a,b,rtol=RTOL,atol=ATOL,equal_nan=True)
    finite=np.isfinite(a)&np.isfinite(b)
    delta=np.abs(a[finite]-b[finite])
    return dict(compared=a.size, nonfinite=int((~finite).sum()), outside_tolerance=int((~ok).sum()),
                max_absolute_difference=float(delta.max()) if delta.size else 0., different_finite=int((delta!=0).sum()))


def add_stat(total, part):
    for key,value in part.items():
        if key=="max_absolute_difference": total[key]=max(total.get(key,0.),value)
        else: total[key]=total.get(key,0)+value


def run(jar, inputs, archive, dest, grouping):
    command=["java","-jar",str(jar),"deeprvat","score-native","--inputs",str(inputs),"--models",str(archive),
             "--grouping",grouping,"--out",str(dest)]
    with dest.with_suffix(".log").open("x") as log:
        subprocess.run(command,stdout=log,stderr=log,check=True)
    warning=dest/"WARNINGS.md"
    if grouping=="source":
        assert "--grouping individual" in warning.read_text() and "--grouping individual" in dest.with_suffix(".log").read_text()
    else:
        assert not warning.exists() or "matches directory names by substring" not in warning.read_text()
    return dest/"results/burdens.tsv"


def compare(args):
    torch.set_num_threads(1)
    models,first=original_models(args.assets)
    args.out.mkdir(exist_ok=False)
    manifest=json.loads((args.inputs/"manifest.json").read_bytes())
    assert sha(args.inputs/"samples.tsv")==manifest["samples_sha256"] and sha(args.inputs/"genes.tsv")==manifest["genes_sha256"]
    samples=read_axis(args.inputs/"samples.tsv","sample_id"); genes=read_axis(args.inputs/"genes.tsv","gene_id")
    archive=args.assets/"pretrained_models.zip"
    assert sha(archive)==ARCHIVE
    captures={k:run(args.jar,args.inputs,archive,args.out/k,k) for k in ("source","individual")}
    stats={k:{"scores":{},"mean":{}} for k in captures}
    source=np.load(args.upstream,allow_pickle=False,mmap_mode="r") if args.upstream is not None else None
    if source is not None: assert source.shape==(len(samples),len(genes),30) and source.dtype==np.float32
    individual=np.load(args.individual_upstream,allow_pickle=False,mmap_mode="r") if args.individual_upstream is not None else None
    if individual is not None: assert source is not None and source.shape==individual.shape and individual.dtype==np.float32
    streams={k:v.open(encoding="utf-8",newline="") for k,v in captures.items()}
    original_direct_agreement = {}
    max_slots=0; all_zero_rows=0; partly_padded_rows=0; differing_mean_rows=0
    try:
        readers={k:csv.reader(v,delimiter="\t") for k,v in streams.items()}
        for key,reader in readers.items():
            prefix="repeat_" if key=="source" else "checkpoint_"
            assert next(reader)==["sample_id","gene_id",*[prefix+str(i) for i in range(30)],"mean"]
        for batch in manifest["batches"]:
            path=args.inputs/batch["file"]; assert sha(path)==batch["sha256"]
            x=np.load(path,allow_pickle=False)
            assert x.dtype==np.float32 and x.shape==tuple(batch["shape"])
            positive=np.any(x!=0,axis=2)
            all_zero_rows+=int((~positive.any(axis=-1)).sum())
            partly_padded_rows+=int((positive.any(axis=-1)&~positive.all(axis=-1)).sum())
            max_slots=max(max_slots,x.shape[3])
            offset=batch["sample_offset"]; count=batch["sample_count"]
            if individual is not None:
                original=source[offset:offset+count];separate=individual[offset:offset+count]
            else:
                with torch.no_grad():
                    xt=torch.from_numpy(x)
                    original, ids=get_burden({"sample":samples[offset:offset+count],"rare_variant_annotations":xt}, models)
                    assert list(ids)==samples[offset:offset+count]
                    # Only two grouped columns differ from their individually loaded checkpoint definitions.
                    separate=original.copy()
                    for i in (1,2): separate[:,:,i]=first[i](xt).cpu().numpy()[:,:,0]
                if source is not None:
                    add_stat(original_direct_agreement,metric(original,source[offset:offset+count]))
            current={"source":original,"individual":separate}
            mean={k:a.mean(axis=2) for k,a in current.items()}
            differing_mean_rows+=int(np.count_nonzero(mean["source"]!=mean["individual"]))
            for key,reader in readers.items():
                scores=np.empty((count,len(genes),30),dtype=np.float32)
                means=np.empty((count,len(genes)),dtype=np.float32)
                for s,sample in enumerate(samples[offset:offset+count]):
                    for g,gene in enumerate(genes):
                        row=next(reader)
                        if row[:2]!=[sample,gene] or len(row)!=33: raise ValueError("Native row identity or width differs")
                        scores[s,g]=row[2:32];means[s,g]=row[32]
                add_stat(stats[key]["scores"],metric(scores,current[key]))
                add_stat(stats[key]["mean"],metric(means,mean[key]))
        for reader in readers.values(): assert next(reader,None) is None
    finally:
        for stream in streams.values(): stream.close()
    if any(m["outside_tolerance"] for s in stats.values() for m in s.values()) or original_direct_agreement.get("outside_tolerance",0):
        raise RuntimeError("At least one native score or saved reference differs beyond tolerance: "+str(stats))
    return dict(status="passed",jar_sha256=sha(args.jar),archive_sha256=ARCHIVE,torch_state_dict_values_sha256=WEIGHTS,
                source_commit="f0a2e2535e32128b67c97b48b48082e6f344a173",checked_model_tensors=300,reversed_checkpoints=10,
                measured_inputs={"samples":len(samples),"genes":len(genes),"batches":len(manifest["batches"]),"maximum_variant_slots":max_slots,
                                "all_zero_sample_gene_rows":all_zero_rows,"rows_with_both_nonzero_and_padding_slots":partly_padded_rows},
                both_ordered_axes_identical=True,original_model_counts_per_reported_repeat=[1,11,11]+[1]*27,
                source_grouping_warning_in_terminal_and_result=True,
                original_grouped_vs_individual_means_different_rows=differing_mean_rows,rtol=RTOL,atol=ATOL,
                native_comparisons=stats,saved_original_vs_direct_loaded_models=original_direct_agreement or None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True);p.add_argument("--assets",type=Path,required=True)
    p.add_argument("--inputs",type=Path,required=True);p.add_argument("--upstream",type=Path)
    p.add_argument("--individual-upstream",type=Path,help="Optional independent original per-checkpoint score array for large streamed comparisons")
    p.add_argument("--out",type=Path,required=True)
    arg=p.parse_args()
    receipt=compare(arg)
    (arg.out/"comparison.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
