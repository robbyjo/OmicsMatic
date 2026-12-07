"""Compare every summary row and every external APOC3 participant score with independent calculations."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def keyed(path,keys):
    with path.open() as f:
        result={}
        for r in csv.DictReader(f,delimiter="\t"):
            k=tuple(r[c] for c in keys)
            assert k not in result
            result[k]=r
        return result


def summaries(root,out):
    refs=keyed(root/"audit/reference-genes.tsv",["phenotype_type","pheno","gene"])
    actual=keyed(out/"genes.tsv",["trait_type","pheno","gene"])
    assert refs.keys()==actual.keys()
    groups=defaultdict(list)
    for (kind,p,g),row in refs.items():
        groups[kind,p].append((g,abs(float(row["signed_h2"]))))
    ranks={}
    for (k,p),values in groups.items():
        last=None
        for idx,(g,x) in enumerate(sorted(values,key=lambda q:(-q[1],q[0])),1):
            if x!=last:
                rank=idx
            ranks[k,p,g]=rank
            last=x
    max_gap_difference=0.
    n=0
    for key,r in refs.items():
        a=actual[key]
        assert int(a["rank_abs_signed_h2"])==ranks[key]
        for col in ("LoF","mis","syn","signed_h2"):
            assert float(a[col])==float(r[col])
        for t,s in [("effect_rows","variant_rows"),("unique_markers","variant_rows"),("positive_beta","beta_positive"),
                    ("negative_beta","beta_negative"),("zero_beta","beta_zero")]:
            assert int(a[t])==int(r[s])
        for k in ("lof_UR","mis_UR","syn_UR"):
            assert a[k]==str(bool(int(r[k]))).lower()
        assert int(a["nonfinite_beta"])==int(a["invalid_PEV"])==0
        assert float(a["max_abs_beta"])==max(abs(float(r[c])) for c in ["min_beta","max_beta"])
        gap=abs(float(r["signed_h2"]))-math.fsum(float(r[c]) for c in ["LoF","mis","syn"])
        max_gap_difference=max(max_gap_difference,abs(gap-float(a["abs_h2_minus_component_sum"])))
        n+=int(a["effect_rows"])
    assert max_gap_difference<1e-14
    t=keyed(root/"audit/reference-traits.tsv",["phenotype_type","pheno"])
    a=keyed(out/"traits.tsv",["trait_type","pheno"])
    assert t.keys()==a.keys()
    for key,row in t.items():
        for target,src in [("gene_records","gene_rows"),("effect_rows","variant_rows"),("positive_signed_h2","positive_genes"),
                           ("negative_signed_h2","negative_genes"),("zero_signed_h2","zero_genes")]:
            assert int(a[key][target])==int(row[src])
    return dict(joined_gene_rows=len(refs),joined_trait_rows=len(t),source_variant_rows=n,checked_gene_rank=True,
                all_component_and_signed_values_match=True,all_unique_key_and_sentinel_counts_match=True,
                all_finite_beta_signs_and_pev_diagnostics_match=True,maximum_component_gap_difference=max_gap_difference)


def apoc3(root,out):
    work=root/"apoc3"
    independent=keyed(work/"independent-scores.tsv",["IID"])
    control=json.loads((root/"STUDY-ORDER-CONTROL.json").read_bytes())
    cols=["PRS_lof","PRS_mis","PRS_syn","PRS"]
    comparisons={}
    def compare(rows,ref):
        assert rows.keys()==ref.keys() and len(rows)==3202
        return {c:{"affected":sum(abs(float(rows[k][c])-float(ref[k][c]))>1e-13 for k in rows),
                   "max_abs":max(abs(float(rows[k][c])-float(ref[k][c])) for k in rows)} for c in cols}
    for prof,prefix,oracle,expected_key in [("primary","","primary","unmodified_R_vs_vcf"),
                                          ("unscored_leading_marker","control-","control","padded_unmodified_R_vs_vcf")]:
        direct=work/(oracle+"-oracle_APOC3_score.txt")
        reference=keyed(direct,["IID"])
        native=keyed(out/(prefix+"score/scores.tsv"),["IID"])
        packaged_path=out/(prefix+"original/original/result_APOC3_score.txt")
        packaged=keyed(packaged_path,["IID"])
        assert reference==packaged
        upstream=compare(reference,independent)
        java=compare(native,independent)
        assert upstream==control[expected_key]
        assert all(v["affected"]==0 and v["max_abs"]<1e-13 for v in java.values())
        warning=(out/(prefix+"original/WARNINGS.md")).read_text()
        marker_warning=control["first_selected_variant"] in warning
        assert marker_warning==(prof=="primary")
        comparisons[prof]={"native_against_vcf":java,"original_against_vcf":upstream,
                          "packaged_original_all_fields_match_direct":True,
                          "packaged_original_byte_identical_to_direct":sha(packaged_path)==sha(direct),
                          "original_first_marker_warning_present":marker_warning}
    expected=json.loads((root/"STUDY-APOC3.json").read_bytes())["included"]
    weights=keyed(out/"score/variant-weights.tsv",["variant"])
    assert set(weights)=={(r["variant"],) for r in expected}
    for r in expected:
        a=weights[r["variant"],]
        assert a["target_flipped"]=="false" and int(a["missing"])==0 and float(a["MAC"])==r["alt_ac"]
        assert a["weight_source"]==("individual" if r["source"]=="direct" else r["weight_key"])
        assert float(a["weight_on_counted_allele"])==r["weight"]
        assert abs(float(a["target_MAF"])-r["alt_af"])<1e-12
    return dict(profiles=comparisons,matched_variant_weights=len(weights),source_fallbacks=sum(r["source"]=="fallback" for r in expected),
                direct_variant_effects=sum(r["source"]=="direct" for r in expected),
                individual_output_storage="Private scientific archive on authorized research host.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--check-existing",action="store_true")
    args=p.parse_args()
    root,jar,out=(q.resolve() for q in [args.root,args.jar,args.out])
    work=root/"apoc3"
    if not args.check_existing:
        out.mkdir(parents=True)
        def run(op,options,target):
            cmd=["java","-Xmx3g","-jar",str(jar),"rareeffect",op,*map(str,options),"--out",str(out/target)]
            with (out/(target+".log")).open("w") as log:
                subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        run("summary",["--h2",root/"RareEffect_h2.zip","--effects",root/"RareEffect_effect_size.zip"],"summary")
        for prefix,bfile in [("","apoc3"),("control-","order-control")]:
            panel=["--bfile",work/bfile,"--gene","APOC3","--groups",work/"groups.txt"]
            run("score",[*panel,"--effects",root/"RareEffect_effect_size.zip","--pheno","30870"],prefix+"score")
            run("original-score",[*panel,"--effects",work/"MarkerID-BETA.tsv"],prefix+"original")
    result=dict(status="PASS_WITH_REPRODUCED_ORIGINAL_READER_DISCREPANCY",jar_sha256=sha(jar),summaries=summaries(root,out/"summary"),external_score=apoc3(root,out))
    (out/"STUDY-NATIVE.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
