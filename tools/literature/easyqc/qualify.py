"""Create fixed GWAS controls, or independently verify packaged EasyQC output against the input tables."""
import argparse
import csv
import json
import math
import statistics
from collections import Counter
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save(path, header, data):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def fixture(folder):
    folder.mkdir()
    studies = []
    refs = []
    def add(name, ea="A", oa="C", eaf=.1, beta=.1, se=.05, p=.04, info=1, strand="+",
            ref=("A","C",.1), pos=None):
        pos = pos or len(studies)+1
        studies.append((name,1,pos,ea,oa,beta,se,p,eaf,info,strand))
        if ref and (1,pos,*ref) not in refs:
            refs.append((1,pos,*ref))
    add("aligned")
    add("swap","C","A",.9,beta=-.1)
    add("reverse","T","G",strand="-")
    add("low",eaf=.0049)
    add("maf_boundary",eaf=.005)
    add("upper_boundary",eaf=.995)
    add("mono",eaf=1)
    add("info_boundary",info=.9)
    add("poor_info",info=.8999)
    add("no_info",info="NA")
    add("absent",ref=None)
    add("mismatch","A","T")
    add("badse",se=0)
    add("zero_p",beta=4,se=.1,p=0)
    add("mnp","AC","GT",ref=("AC","GT",.1))
    add("insertion","A","AT",beta=-.2,eaf=.8,ref=("AT","A",.2))
    add("coded","D","I",beta=-.2,eaf=.8,ref=("I","D",.2))
    add("duplicate",pos=18)
    add("duplicate",pos=18)
    add("multi_A","A","C",pos=20)
    add("multi_T","T","C",ref=("T","C",.1),pos=20)
    add("border",eaf=.301)
    add("palindrome","A","T",ref=("A","T",.05))
    add("out_of_range",p=1.5)
    save(folder/"input.tsv","id chr pos ea oa beta se p eaf info strand",studies)
    save(folder/"reference.tsv","chr pos a1 a2 af",refs)
    save(folder/"studies.tsv","study input reference build reference_build n",
         [("controls","input.tsv","reference.tsv","GRCh37","GRCh37",1600)])
    save(folder/"controls.tsv","id effect_allele expected_sign",
         [("swap","C","-"),("absent","A","+"),("aligned","T","+"),("reverse","A","-")])


def compare(profile, manifest, output, fixed):
    cohorts = rows(output/"cohorts.tsv")
    medians = rows(output/"se-n.tsv")
    stats = []
    for i, study in enumerate(rows(manifest)):
        folder = output/f"study-{i+1:03}"
        source = rows(manifest.parent/study["input"])
        panel = {(r["chr"],r["pos"],frozenset((r["a1"],r["a2"]))):r
                 for r in rows(manifest.parent/study["reference"])}
        valid = rows(folder/"harmonized.tsv")
        diagnostics = rows(folder/"diagnostics.tsv")
        excluded = rows(folder/"exclusions.tsv")
        assert len(valid) == len(diagnostics) == int(cohorts[i]["retained"])
        assert sorted(int(r["rowid"]) for r in valid+excluded) == list(range(1,len(source)+1))
        if fixed:
            names = {"aligned","swap","reverse","maf_boundary","upper_boundary","info_boundary","zero_p","border","palindrome"}
            if profile=="P162": names |= {"low","mono","poor_info","no_info","insertion","coded","multi_A","multi_T"}
            assert {r["id"] for r in valid} == names, [r["id"] for r in valid]
            if profile=="P162":
                assert [r["outcome"] for r in rows(folder/"positive-controls.tsv")] == ["concordant","absent","allele_mismatch","discordant"]
        else:
            eligible = {r["id"] for r in source if
                        (r["chr"],r["pos"],frozenset((r["ea"],r["oa"]))) in panel and
                        (profile=="P162" or .005<=float(r["eaf"])<=.995)}
            assert eligible == {r["id"] for r in valid}
        swaps=0
        for row,d in zip(valid,diagnostics):
            raw=source[int(row["rowid"])-1]
            assert (row["chr"],row["pos"]) == (raw["chr"],raw["pos"])
            ea,oa=raw["ea"],raw["oa"]
            if raw.get("strand")=="-":
                trans=str.maketrans("ACGT","TGCA")
                ea,oa=ea.translate(trans)[::-1],oa.translate(trans)[::-1]
            ref=panel[(raw["chr"],raw["pos"],frozenset((ea,oa)))]
            assert (row["EA"],row["OA"]) == (ref["a1"],ref["a2"])
            swap=ea!=ref["a1"]
            swaps+=swap
            beta=float(raw["beta"])*(-1 if swap else 1)
            eaf=1-float(raw["eaf"]) if swap else float(raw["eaf"])
            assert math.isclose(float(row["BETA"]),beta,rel_tol=1e-12)
            assert math.isclose(float(row["EAF"]),eaf,abs_tol=2e-14)
            z=beta/float(raw["se"])
            assert math.isclose(float(d["z"]),z,rel_tol=1e-12)
            p=float(raw["p"])
            assert math.isclose(float(d["minus_log10_reported_p"]),-math.log10(p) if p else math.inf,abs_tol=1e-12)
            wald=math.erfc(abs(z)/math.sqrt(2))
            expected=-math.log10(wald) if wald else 349.1359764636819  # z=40, high precision log tail
            assert math.isclose(float(d["minus_log10_wald_p"]),expected,rel_tol=1e-12,abs_tol=1e-13)
            assert math.isclose(float(d["abs_difference"]),abs(eaf-float(ref["af"])),abs_tol=2e-14)
            assert (d["over_0.2"]=="true")== (float(d["abs_difference"])>.2)
        median=statistics.median(float(source[int(r["rowid"])-1]["se"]) for r in valid)
        assert math.isclose(float(medians[i]["inverse_median_se"]),1/median,rel_tol=1e-12)
        assert math.isclose(float(medians[i]["sqrt_n"]),math.sqrt(int(study["n"])))
        if profile=="P162":
            for png in (folder/"p-z.png",folder/"allele-frequencies.png",output/"se-n.png"):
                assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        stats.append(dict(study=study["study"],input=len(source),retained=len(valid),swapped=swaps,
                          excluded=dict(Counter(r["reason"] for r in excluded)),allele_and_statistic_comparison="passed"))
    return stats


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest="command",required=True)
    mk=sub.add_parser("fixture");mk.add_argument("folder",type=Path)
    ck=sub.add_parser("compare");ck.add_argument("profile",choices=["P150","P162"])
    ck.add_argument("manifest",type=Path);ck.add_argument("output",type=Path);ck.add_argument("--fixed",action="store_true")
    args=cli.parse_args()
    if args.command=="fixture":fixture(args.folder)
    else:print(json.dumps(compare(args.profile,args.manifest,args.output,args.fixed),indent=2))
