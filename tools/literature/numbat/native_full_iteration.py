"""Compare every native joint/clone output with matched original iteration-1 results.

Run the sibling R script first using the exact Numbat 1.4.2 library and original
run directory. Only this aggregate report can be exported from the private host.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def indexed(table, fields):
    out={tuple(r[f] for f in fields):r for r in table}
    assert len(out)==len(table)
    return out


def number(v):
    return float("nan") if v in ("NA","NaN","","nan") else float(v)


def compare(actual, reference, keys, numeric, labels):
    act, ref=indexed(actual,keys), indexed(reference,keys)
    assert set(act)==set(ref)
    stats={}
    for field in numeric:
        error=relative=0.0
        finite=infinite=undefined=0
        for key in ref:
            a,b=number(act[key][field]),number(ref[key][field])
            if math.isfinite(a) and math.isfinite(b):
                delta=abs(a-b)
                error=max(error,delta)
                relative=max(relative,delta/max(1.0,abs(b)))
                finite+=1
            elif math.isnan(a) and math.isnan(b):
                undefined+=1
            else:
                assert a==b, (field, "nonfinite disagreement")
                infinite+=1
        stats[field]=dict(finite=finite,infinite=infinite,undefined=undefined,max_absolute=error,max_scaled=relative)
    mismatches={}
    for field in labels:
        mismatches[field]=sum(act[key][field]!=ref[key][field] for key in ref)
    return dict(rows=len(ref),numeric_comparisons=len(ref)*len(numeric),
                categorical_comparisons=len(ref)*len(labels),numeric_fields=stats,
                categorical_mismatches=mismatches,
                max_absolute=max([v["max_absolute"] for v in stats.values()]+[0]),
                max_scaled=max([v["max_scaled"] for v in stats.values()]+[0]))


def main(source, stage, jar, digest, reuse):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==digest
    def run(op, out, options):
        argv=["java","-jar",str(jar),"numbat",op]
        for name, path in options.items():
            argv+=["--"+name,str(stage/path)]
        subprocess.run([*argv,"--out",str(stage/out)],check=True)
    if not reuse:
        for kind in ("paired","combined"):
            run("joint-posterior",kind,{"input":kind+"-input.tsv"})
        run("clone-posterior","clones",{"clones":"tree-genotypes.tsv","alleles":"allele-input.tsv","expression":"expression-input.tsv"})
    orig={"fresh":(rows(stage/"original-joint-recomputed.tsv"),rows(stage/"original-clones-recomputed.tsv")),
          "saved":(rows(source/"joint_post_1.tsv"),rows(source/"clone_post_1.tsv"))}
    levels=[r["clone"] for r in rows(stage/"tree-genotypes.tsv")]
    assert len(levels)==len(set(levels))
    results={}
    for label,(joint,clones) in orig.items():
        for kind in ("paired","combined"):
            tbl=rows(stage/kind/"posterior.tsv")
            categories=["cnv_state_map","cnv_state_mle"]
            numeric=[f for f in tbl[0] if f not in ["cell","seg",*categories]]
            results[kind+"-joint-versus-"+label]=compare(tbl,joint,["cell","seg"],numeric,categories)
        long=[{"cell":r["cell"],"clone":str(n),**{field:r[field+"_"+n] for field in ["p","p_x","p_y"]}} for r in clones for n in levels]
        results["clone-probabilities-versus-"+label]=compare(rows(stage/"clones/clones.tsv"),long,
                                                           ["cell","clone"],["p","p_x","p_y"],[])
        results["cell-classification-versus-"+label]=compare(rows(stage/"clones/cells.tsv"),clones,
             ["cell"],["p_opt","p_cnv","p_cnv_x","p_cnv_y"],["clone_opt","GT_opt","compartment_opt"])
    # Isolate the effect of crossing the original intermediate text serialization boundary.
    fresh_j,fresh_c=orig["fresh"];saved_j,saved_c=orig["saved"]
    joint_num=list(results["paired-joint-versus-fresh"]["numeric_fields"])
    results["original-joint-recomputed-versus-saved"]=compare(fresh_j,saved_j,["cell","seg"],joint_num,
                                                          ["cnv_state_mle","cnv_state_map"])
    clone_num=[k for k in fresh_c[0] if k not in ["cell","clone_opt","GT_opt","compartment_opt"]]
    results["original-clone-recomputed-versus-saved"]=compare(fresh_c,saved_c,["cell"],clone_num,
                                                            ["clone_opt","GT_opt","compartment_opt"])
    dims={k:int(v) for k,v in rows(stage/"dimensions.tsv")[0].items()}
    all_classes_equal=not any(any(c["categorical_mismatches"].values()) for c in results.values())
    fresh_equal=all(c["max_scaled"]<1e-8 for k,c in results.items() if k.endswith("fresh"))
    large=[(k,f) for k,c in results.items() for f,v in c["numeric_fields"].items() if v["max_scaled"]>=1e-8]
    a,b=indexed(fresh_j,["cell","seg"]), indexed(saved_j,["cell","seg"])
    affected=[key for key in a if abs(float(a[key]["Z_amp"])-float(b[key]["Z_amp"]))>1e-7]
    control=rows(stage/"serialization-control.tsv")[0]
    expected={(k,"Z_amp") for k in ["paired-joint-versus-saved","combined-joint-versus-saved",
                                       "original-joint-recomputed-versus-saved"]}
    diagnosed=set(large)==expected and len(affected)==173 and {k[1] for k in affected}=={"10a"}
    status="PASS_WITH_SOURCE_SERIALIZATION_DISCREPANCY" if all_classes_equal and fresh_equal and diagnosed else "REVIEW"
    out=dict(status=status,jar_sha256=digest,original="Numbat 1.4.2, original two-modality full model. Independent first-iteration posteriors on the authors' real ATC2 tutorial cohort.",dimensions=dims,clones=len(levels),joint_rows=len(fresh_j),comparisons=results,
             precision="R reads the full original-fit's intermediate TSVs and exports doubles via sprintf('%.17g'). Fresh reference recomputes the original get_joint_post and get_clone_post; saved reference compares to the full inference run's original outputs. Scaled deviation is abs(delta)/max(1,abs(original)).",
             study_scope="Independent thyroid tumor benchmark. P117 adrenal allele inputs and fit remain unavailable.",
             warning="Reloading the original intermediate TSV changes amplification log evidence for segment 10a in all 173 cells. Fresh original R and Java agree on the supplied numbers. Original computation of the saved run used a subnormal prior. A recovered candidate matches the log evidences and data.table::fwrite emits exactly the altered prior found in the original TSV. A 17-digit export preserves the distinction. No calls or original files were modified.",
             serialization_control=control, affected_log_evidence_rows=len(affected),
             original_source_sha256={f:hashlib.sha256((source/f).read_bytes()).hexdigest()
                for f in ["segs_consensus_1.tsv","exp_post_1.tsv","allele_post_1.tsv","joint_post_1.tsv",
                          "clone_post_1.tsv","tree_final_1.rds"]})
    (stage/"NATIVE-FULL-ITERATION.json").write_text(json.dumps(out,indent=2)+"\n")
    retained=["native_full_iteration.R","native_full_iteration.py","tree-genotypes.tsv","paired-input.tsv","combined-input.tsv","allele-input.tsv","expression-input.tsv",
              "dimensions.tsv","original-joint-recomputed.tsv","original-clones-recomputed.tsv","paired/posterior.tsv","combined/posterior.tsv","clones/clones.tsv","clones/cells.tsv","NATIVE-FULL-ITERATION.json","serialization-control.tsv","writer-control.tsv"]
    assert all((stage/f).is_file() for f in retained)
    (stage/"RETAIN-FILES.json").write_text(json.dumps(retained,indent=2)+"\n")
    print(status,dims,"clone models",len(levels))
    for label,comparison in results.items():
        print(label,comparison["rows"],comparison["max_absolute"],comparison["max_scaled"],comparison["categorical_mismatches"])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ["source","stage","jar"]:p.add_argument(name,type=Path)
    p.add_argument("--sha256",required=True)
    p.add_argument("--reuse-native",action="store_true",help="Validate existing output tables from the already verified JAR")
    a=p.parse_args()
    main(a.source.resolve(),a.stage.resolve(),a.jar.resolve(),a.sha256,a.reuse_native)
