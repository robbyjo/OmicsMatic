"""Combine verified direct R, packaged R, native Java and MIT Python results."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def qualify(args):
    original, native, python = (load(p) for p in [args.original, args.native, args.python])
    jar = sha(args.jar)
    if any(r["package_sha256"]!=jar for r in (original,native,python)):
        raise ValueError("Package digests differ")
    if original["engine"]!="original" or native["engine"]!="native":
        raise ValueError("Unexpected engine")
    if original["status"]!="PASS" or native["status"]!="PASS":
        raise ValueError("Review measured discrepancies before qualifying")
    release_files = {"segmented_1.6-4.tar.gz":"472c08ae3eb1c4e784aba45f3e745b0e946bef77c26fbb9f103fd35e1a349191",
                     "mixtools_1.0.4.tar.gz":"62f4b0a17ce520c4f8ed50ab44f120e459143b461a9e420cd39056ee4fc8798c",
                     "viper_1.6.1.tar.gz":"194eb0f01cc2153eeb7f994d1aedc27b5ce5ad6b448bb6938a603fae4e3fd85f"}
    if any(sha(args.sources/f)!=h for f,h in release_files.items()):
        raise ValueError("Unexpected GPL release archive")
    def overview(result):
        rows=[t for profile in result["profiles"].values() for t in profile.values()]
        return {"profiles":len(result["profiles"]), "tables":len(rows),
                "numeric_cells":sum(t["numeric_cells"] for t in rows),
                "max_absolute_error":max(t["max_absolute_error"] for t in rows),
                "outside_tolerance":sum(t["outside_tolerance"] for t in rows),
                "nonfinite_differences":sum(t["nonfinite_label_differences"] for t in rows)}
    for r in (original,native):
        if overview(r)["numeric_cells"]!=34968 or overview(r)["profiles"]!=9:
            raise ValueError("Reference coverage differs from the selected B-cell data")
    if len(python["profiles"])!=6:
        raise ValueError("Unexpected Python profiles")
    control=python["profiles"]
    for power in (1,2,4):
        b=control[f"bcell-power{power}"]
        z=control[f"zero-power{power}"]
        if b["finite_scores"]!=480 or b["outside_tolerance"] or b["nonfinite_differences"]:
            raise ValueError("Unexpected real B-cell multi-network discrepancy")
        if z["outside_tolerance"] or len(z["nonfinite_differences"])!=3:
            raise ValueError("Unexpected synthetic zero-activity result")
        if not all(c["regulator"]=="Zero" and float(c["python"])==0 and c["native"]=="NaN"
                   for c in z["nonfinite_differences"]):
            raise ValueError("Zero-activity differences changed")
    reference=load(args.reference)
    if not reference["full_generation_readback"] or not reference["generation"]:
        raise ValueError("Unverified GPL data generation")
    return dict(status="PASS",package_sha256=jar,r_release="1.6.1",
                release_role="Historical open comparator; pancreatic study R release unspecified.",
                licensed_r_meta="Execution unavailable without a later authorized R release; GPL 1.6.1 has no metaVIPER.",
                reference_sha256=sha(args.reference), original_archive_sha256=release_files,
                bcell_input_sha256={n:sha(args.data/n) for n in
                    ["expression.tsv","groups.tsv","regulon.tsv","small-regulon.tsv","two-networks.tsv"]},
                original_summary=overview(original),native_summary=overview(native),
                original=original["profiles"],native=native["profiles"],
                python_comparison_sha256=sha(args.python),
                python_scope="Six measured profiles. Three integer powers on B cells plus three zero-activity controls. "
                             "Python zero denominators yield zero; Java retains NaN. The Python release has no R sigmoid mode.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("data","sources","jar","original","native","python","reference","out"):
        p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    report=qualify(a)
    with a.out.open("x") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")
