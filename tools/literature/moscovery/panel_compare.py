"""Compare the P216 source design, GRCh38 GC and historical group memberships."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def table(path):
    with path.open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def qualify(jar, refs, fasta, out):
    out.mkdir()
    chosen, panel = out / "selection", out / "matching"
    def run(op, *args):
        subprocess.run(["java","-Xmx4g","-jar",str(jar),"moscovery",op,*map(str,args),
                        "--no-config","--no-log"],check=True)
    run("select-targets","--gtf",refs/"Homo_sapiens.GRCh38.112.chr.gtf.gz",
        "--capture",refs/"ukb_xgen_plus_spikein.GRCh38.bed","--out",chosen)
    targets=(chosen/"targets.bed").read_text().splitlines()
    deposited=["\t".join(s.split("\t")[1:]) for s in
               (refs/"xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed").read_text().splitlines()[1:]]
    require(targets==deposited and len(targets)==184,"Initial Y targets differ from release")
    run("match-controls","--targets",chosen/"targets.bed","--candidates",refs/"xgen_plus_spikein.GRCh38.mcas.count.bed",
        "--reference",fasta,"--out",panel)
    matches, exons, hist = (table(p) for p in (panel/"matching.tsv",refs/"exons.tsv",refs/"historical-units.tsv"))
    require(len(matches)==len(exons)==len(hist)==46169,"Model row counts differ")
    by_id, groups, bed = {}, [], []
    worst = 0
    for m,e,h in zip(matches,exons,hist):
        require(e["id"]==h["id"],"Historical exon order mismatch")
        require(all(m[k]==e[k] for k in ("CHR","start","end","chrY","length")),"Exon mismatch")
        require(float(m["GC"])==float(e["GC"]),"GC mismatch: "+e["id"])
        require(m["discarded"].lower()==h["discarded"].lower(),"Discard mismatch: "+e["id"])
        worst=max(worst,abs(float(m["distance"])-float(h["distance"])))
        sub=m["subclass"]
        require(sub==(h["subclass"] or "NA"),"Subclass mismatch: "+e["id"])
        if sub=="NA":
            continue
        by_id[e["id"]]=(sub,m["chrY"])
        row="\t".join(m[k] for k in ("CHR","start","end"))
        bed.append(row)
        groups.append(row+"\t"+m["chrY"]+"\t"+sub)
    require(worst<1e-12,"Propensity difference exceeds 1e-12")
    require((panel/"regions.bed").read_text().splitlines()==bed,"Coverage BED mismatch")
    require((panel/"groups.bed").read_text().splitlines()==groups,"Five-column BED mismatch")
    gold=table(refs/"historical-pairs.tsv")
    require(len(gold)==18114 and len({r["control_id"] for r in gold})==18114,"Historical control count differs")
    for r in gold:
        require(by_id[r["treated_id"]]==(r["subclass"],"1") and by_id[r["control_id"]]==(r["subclass"],"0"),
                "Y/control membership mismatch")
    sizes=Counter(s for s,t in by_id.values() if t=="0")
    result=dict(status="PASS",jar_sha256=sha(jar),fasta_sha256=sha(fasta),fai_sha256=sha(Path(str(fasta)+".fai")),
                genes=len(table(chosen/"genes.tsv")),initial_y_exact_order=len(targets),fitted_units=len(matches),
                selected_model_rows=len(by_id),eligible_controls=len(exons)-len(targets),
                each_unit_coordinates_GC_length_treatment_discard_subclass_verified=True,
                max_absolute_propensity_difference=worst,matched_controls_and_pair_memberships=len(gold),
                controls_per_y_histogram=dict(sorted(Counter(sizes.values()).items())),
                output_sha256={p.name:sha(p) for p in [chosen/"targets.bed",panel/"gc.tsv",panel/"groups.bed",panel/"regions.bed",panel/"matching.tsv"]},
                archived_inputs_sha256={p.name:sha(p) for p in refs.iterdir() if p.is_file()},
                interpretation="The saved fit precedes the cohort-specific filtering used for the final 173-target xGen panel.")
    (out/"PANEL-COMPARISON.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","refs","fasta","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    a=parser.parse_args()
    qualify(a.jar.resolve(),a.refs.resolve(),a.fasta.resolve(),a.out.resolve())
