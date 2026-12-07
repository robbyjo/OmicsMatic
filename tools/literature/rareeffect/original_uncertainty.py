"""Compare packaged PEVs to in-memory original values, and check a retained allele reorientation."""
import argparse,json,math
from pathlib import Path
from original_direct import table
def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);r=ap.parse_args().root.resolve();report=json.loads((r/"ORIGINAL-COMPARISON.json").read_text());tag=report["jar_sha256"][:12]
    audit=[]
    for prefix,export in [("official-",""),("three-","three-"),("threeflip-","threeflip-"),("human-","human-")]:
        for sub in (("expression","binary") if prefix=="human-" else ("quantitative","binary")):
            case=prefix+sub;org=table(r/"exports"/(export+sub)/"unrounded.tsv");pack=table(r/("packaged-"+tag)/(case+"-fit")/"original/prediction-error-variance.tsv")
            pairs={b["MarkerID"]:float(b["PEV_from_reported_SE"]) for b in pack};diff=max(abs(float(a["PEV"])-pairs[a["variant"]]) for a in org)
            assert all(math.isclose(float(a["PEV"]),pairs[a["variant"]],rel_tol=3e-13,abs_tol=1e-14) for a in org)
            audit.append(dict(case=case,unrounded_PEVs=len(org),max_absolute_error=diff))
    orient=[]
    for sub in ("quantitative","binary"):
        key=lambda s:{u["MarkerID"]:u for u in table(r/"direct"/(s+sub)/"result_effect.txt")}
        before=key("three-");after=key("threeflip-");assert set(before)==set(after)
        for v in before:
            b=before[v];a=after[v];sgn=-1 if v=="rs21" else 1
            assert math.isclose(float(b["BETA"]),sgn*float(a["BETA"]),rel_tol=1e-12,abs_tol=1e-12)
            assert math.isclose(float(a["SE"]),float(b["SE"]),rel_tol=1e-12,abs_tol=1e-12)
            if v=="rs21":assert a["Allele1"]==b["Allele2"] and a["Allele2"]==b["Allele1"] and int(a["AC_Allele2"])+int(b["AC_Allele2"])==2000
        orig=table(r/"direct"/("three-"+sub)/"result_h2.txt");flip=table(r/"direct"/("threeflip-"+sub)/"result_h2.txt")
        assert all(math.isclose(float(x["h2_signed"]),float(y["h2_signed"]),rel_tol=1e-12,abs_tol=1e-12) for x,y in zip(orig,flip))
        orient.append(dict(trait=sub,reversed_marker="rs21",compared_effects=len(before),complementary_allele_counts=True,signed_group_variances_unchanged=True))
    (r/"ORIGINAL-UNCERTAINTY.json").write_text(json.dumps(dict(status="PASS",jar_sha256=report["jar_sha256"],unrounded=audit,allele_orientation=orient),indent=2)+"\n")
if __name__=="__main__":main()
