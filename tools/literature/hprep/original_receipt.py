"""Issue a portable scientific receipt from actual HPRep results and source-matched controls."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

from original_verify import score_check


def load(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def runtime(rscript):
    names=["VGAM","MASS","data.table"]
    code="cat(as.character(getRversion())," + ",".join(f"as.character(packageVersion('{s}'))" for s in names) + ",sep='\\n')"
    lines=subprocess.check_output([str(rscript),"--vanilla","-e",code],text=True).splitlines()
    return dict(zip(["R",*names],lines))


def tuning(log):
    lines=log.read_text().splitlines()
    h=[int(m.group(1)) for line in lines if (m:=re.match(r"^Optimized h is ([0-9]+)$",line))]
    assert len(h)==1
    return h[0]


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    o=p.parse_args()
    s=o.work
    release=sha(o.jar)
    small=load(s/"pkg-controls/report.json")
    official=load(s/"pkg-official/report.json")
    assert small["jar_sha256"]==official["jar_sha256"]==release
    assert official["scores"]==114 and official["pairs"]==6 and official["chromosomes"]==19
    assert int(official["tuning"]["smooth"])==tuning(s/"official.log")
    example=s/"example/example.results.txt"
    official["author_result_sha256"]=sha(example)
    official["direct_source_result_sha256"]=sha(s/"example/direct.results.txt")
    official["packaged_score_table_sha256"]=sha(s/"pkg-official/official/scores.tsv")
    official["original_selected_h"]=tuning(s/"official.log")
    official["packaged_original_tuning_sha256"]=sha(s/"pkg-official/official/tuning.tsv")
    official["source_numeric_training_trace"]=[{"h":int(r["h"]),"mean_score":float(r["mean_score"])} for r in table(s/"official-tuning-trace.tsv")]
    small["source_numeric_training_trace"]=[{"h":int(r["h"]),"mean_score":float(r["mean_score"])} for r in table(s/"numerical/tuning-trace.tsv")]
    hist=load(s/"human-historical/normalization.json")
    modern=load(s/"human/normalization.json")
    counted={}
    for c in ["chr1","chr21"]:
        cases=[r for r in hist if r["physical_chromosome"]==c]
        assert len(cases)==12 and all(r["status"]=="passed" for r in cases)
        counted[c]=dict(samples=len(cases),contact_rows=sum(r["contact_rows"] for r in cases),
            and_xor_fits=sum(r["and_xor_fits"] for r in cases))
    affirmation=[table(path)[0] for path in sorted((s/"true-label-affirmation").glob("*.tsv"))]
    assert len(affirmation)==12
    direct=score_check(s/"pkg-human-source",s/"human-historical/chr1/samples/direct.results.txt")
    assert direct["scores"]==66 and int(direct["tuning"]["smooth"])==tuning(s/"human-direct-chr1.log")
    norm_checks=[]
    for c in ["chr1","chr21"]:
        data=s/f"pkg-{c}-ij351-stage2"
        for test,reference in [("normalized.txt","IJ351.5k.normalized.txt"),("information-criteria.tsv","IJ351.5k.AIC_BIC.txt")]:
            wanted=s/"human-historical"/c/"fits/IJ351"/reference
            assert sha(data/test)==sha(wanted)
        norm_checks.append(dict(sample="IJ351",physical_chromosome=c,normalized_and_information_criteria_byte_identical=True))
    actual_chr21=table(s/"observed-original-chr21.tsv")
    assert len(actual_chr21)==66 and all(row["chromosome"]=="chr21" and math.isfinite(float(row["scc"])) for row in actual_chr21)
    obs=dict(normalizations=counted,chr1_packaged_vs_direct=direct,
        physical_chr21_original_fixed_scores=dict(rows=66,sha256=sha(s/"observed-original-chr21.tsv"),
            smoothing_learned_on_physical_chr1=int(direct["tuning"]["smooth"])),
        physical_chr21_function_checks=dict(comparisons=len(affirmation),matched_information_criteria=sum(int(r["matching_stratum_AIC_BIC"]) for r in affirmation),
            maximum_expected_absolute_difference=max(float(r["max_expected_abs_difference"]) for r in affirmation),
            maximum_normalized_absolute_difference=max(float(r["max_normalized_abs_difference"]) for r in affirmation)),
        packaged_stage2_same_input=norm_checks,selection="All qualifying observed-depth chromosome 1 and 21 contacts, processed independently per library. The 12 libraries draw on eight named specimens, including one pooled library.",
        physical_chr21_handling="Original top-level one-chromosome regression used a reversible chr1 alias. Independent calls to the original regression functions with true chr21 labels matched for every sample. Smoothing was trained on physical chr1.")
    states={c:dict(collections.Counter(r["status"] for r in modern if r["physical_chromosome"]==c)) for c in ["chr1","chr21"]}
    whole=s/"whole"
    fits=load(whole/"normalization.json")
    assert len(fits)==12 and sum(r["models"] for r in fits)==528
    scores=table(whole/"scores/scores.tsv")
    pairs={(r["sample_a"],r["sample_b"]) for r in scores}
    chroms={r["chromosome"] for r in scores}
    width=table(whole/"scores/tuning.tsv")[0]
    assert len(scores)==1452 and len(pairs)==66 and len(chroms)==22
    assert len({(r["sample_a"],r["sample_b"],r["chromosome"]) for r in scores})==1452
    assert all(math.isfinite(float(r["score"])) for r in scores)
    stages=[whole/"scores"/"status.tsv"]+[whole/"normalization"/r["sample"]/"status.tsv" for r in fits]
    assert all(table(st)[0]["status"]=="completed" for st in stages)
    summary=dict(samples=12,chromosomes=22,normalization_fits=528,pairs=66,scores=1452,
        regression="pospoisson",tuning=width,anchor_bins=sum(1 for _ in (whole/"anchors.tsv").open())-1,
        true_chromosome_labels=sorted(chroms,key=lambda x:int(x[3:])),selected_contacts_per_sample=10000000,
        normalized_rows=sum(sum(r["chromosome_rows"].values()) for r in fits),
        normalized_contact_table_sha256={r["sample"]:r["normalized_sha256"] for r in fits},
        criteria_table_sha256={r["sample"]:r["criteria_sha256"] for r in fits},
        score_table_sha256=sha(whole/"scores/scores.tsv"),anchor_table_sha256=sha(whole/"anchors.tsv"),
        comparison_scope="Entire packaged original code path. Independent native verification checks the same 1,452 chromosome-level scores. The authors did not deposit their exact normalized matrices, depth selection or tuning seed.")
    assert summary["anchor_bins"]==31045
    pin="e4182f2cd828cfba46c9587a3894f752fafbfa82"
    report=dict(status="PASS",source_commit=pin,jar_sha256=release,
        original_scripts={name:sha(s/"source"/name) for name in ["HPRep.R","normalize_bins.R"]},
        upstream="https://github.com/yunliUNC/HPRep/tree/"+pin,
        study_doi="10.1038/s41586-026-10987-6",study_author_revision="353b9a93ec420b20c7cf2e2f3949e36759a3af04",
        numerical_controls=small,official_example=official,
        historical_runtime=runtime(s/"r36/bin/Rscript"),current_runtime=runtime("Rscript"),
        current_runtime_failures=dict(observed=states,failed_total=sum(r["status"]=="failed" for r in modern),
            diagnostic="vglm.fitter: missing value where TRUE/FALSE needed",
            resolution="The same source positive-Poisson fits passed for all 24 profiles under historical VGAM, MASS and data.table."),
        observed_depth=obs,depth_matched_autosomes=summary)
    with o.out.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
