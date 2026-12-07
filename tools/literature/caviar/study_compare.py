"""Compare the four measured frontal-cortex windows to the original CAVIAR 2.0 executable."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def read_table(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source,delimiter="\t"))


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def axes(folder):
    fields = ["rsid","chromosome","position","allele1","allele2"]
    with (folder/"axis.tsv").open("w") as axis, (folder/"effects.tsv").open("w") as effects:
        axis.write("\t".join(fields)+"\n")
        effects.write("\t".join(fields+["z"])+"\n")
        for line in (folder/"z.tsv").read_text().splitlines():
            key, value = line.split()
            chrom, pos, ref, alt, build = key.split("_")
            assert build=="b38"
            row = [key,chrom.removeprefix("chr"),pos,alt,ref]
            axis.write("\t".join(row)+"\n")
            effects.write("\t".join(row+[value])+"\n")


def main(a):
    audit = json.loads((a.brain/"input-audit.json").read_bytes())
    outputs = {}
    total, maximum = 0, 0.0
    for locus in audit["loci"]:
        gene = locus["gene"]
        src = a.brain/gene
        axes(src)
        eligible = locus["maximum_absolute_z"] >= 2
        if eligible:
            direct = src/"direct"
            direct.mkdir(exist_ok=True)
            if not (direct/"caviar_post").exists():
                subprocess.run([str(a.executable),"-l",str((src/"ld.tsv").resolve()),"-z",str((src/"z.tsv").resolve()),
                                "-c","1","-o",str((direct/"caviar").resolve())],cwd=direct,check=True)
            probabilities = {r[0]:(float(r[1]),float(r[2])) for r in
                             (line.split() for line in (direct/"caviar_post").read_text().splitlines())}
            selected = (direct/"caviar_set").read_text().splitlines()
            assert len(probabilities)==locus["matched_variants"] and len(set(selected))==len(selected)
        result = {"variants":locus["matched_variants"],"regional_maximum_absolute_Z":locus["maximum_absolute_z"],
                  "P104_named_variant_signed_Z_in_GTEx":locus["lead_signed_z"],"methods":{}}
        for mode, operation in [("native","finemap"),("original","original")]:
            dest = src/a.label/mode
            cmd = ["java","-jar",str(a.jar),"caviar",operation,"--z",str(src/"effects.tsv"),"--ld",str(src/"ld.tsv"),
                   "--ld-variants",str(src/"axis.tsv"),"--alignment","alleles","--profile","p104","--model-version","2.0","--out",str(dest)]
            if mode=="original":
                cmd.extend(["--executable",str(a.executable)])
            if a.existing:
                status = json.loads((dest/"analysis-status.json").read_bytes())
                run = subprocess.CompletedProcess(cmd,status["exit_code"],stdout="",stderr="")
            else:
                run = subprocess.run(cmd,capture_output=True,text=True)
            if not eligible:
                if run.returncode!=3 or not (dest/"WARNINGS.md").exists() or (dest/"posterior.tsv").exists():
                    raise ValueError(f"{gene} {mode} should skip: {run.stderr[:400]}")
                result["methods"][mode] = dict(exit=3,posterior_rows=0,warning_visible=True)
                continue
            if run.returncode:
                raise RuntimeError(f"{gene} {mode} failed: {run.stderr[:400]}")
            rows = read_table(dest/"posterior.tsv")
            assert [r["rsid"] for r in rows]==list(probabilities)
            if [r["rsid"] for r in read_table(dest/"credible-set.tsv")]!=selected:
                raise ValueError(f"{gene} {mode} source set differs")
            errors = []
            for r in rows:
                rs = r["rsid"]
                assert (r["selected"].lower()=="true")==(rs in selected)
                for c, value in zip(["set_weight","causal_posterior"],probabilities[rs]):
                    got = float(r[c])
                    if not math.isclose(got,value,rel_tol=6e-6,abs_tol=1e-12):
                        raise ValueError(f"{gene} {mode} {rs} {c}: {got} vs {value}")
                    errors.append(abs(got-value))
            maximum = max(maximum,*errors)
            total += len(errors)
            result["methods"][mode] = dict(exit=0,posterior_rows=len(rows),credible_set_size=len(selected),
                posterior_numbers_compared=len(errors),maximum_absolute_difference_vs_printed_source=max(errors),
                all_source_set_ids_and_flags_match=True)
            if mode=="native":
                summary = read_table(dest/"summary.tsv")[0]
                result["methods"][mode]["native_ld_ridge"] = float(summary["ld_ridge"])
                if result["methods"][mode]["native_ld_ridge"] > 0:
                    assert "diagonal" in (dest/"WARNINGS.md").read_text().lower()
        if eligible:
            result["source_total_causal_posterior"]=sum(v[1] for v in probabilities.values())
            result["selected_normalized_mass"]=sum(probabilities[k][0] for k in selected)
            result["source_set_size"]=len(selected)
        outputs[gene]=result
    receipt=dict(status="PASS",scope="Independent GTEx v8 bulk frontal-cortex eQTL windows at four P104 lead rsIDs, using publicly available 1000 Genomes EUR LD.",
        jar_sha256=sha(a.jar),original_executable_sha256=sha(a.executable),results=outputs,
        numeric_posterior_values_checked=total,maximum_absolute_difference_vs_printed_original=maximum)
    a.out.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["brain","jar","executable","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--label",default="final")
    p.add_argument("--existing",action="store_true",help="Check a completed run again without overwriting its output")
    main(p.parse_args())
