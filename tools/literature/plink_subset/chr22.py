# SPDX-License-Identifier: GPL-3.0-or-later
"""Public QTLtools 1.3.1 chr22 control against both pinned PLINK branches."""
import argparse
import json
import subprocess
from pathlib import Path

from compare import digest, metadata, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "plink1", "plink2", "vcf", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    java, jar = args.java.resolve(), args.jar.resolve()
    v1, v2 = args.plink1.resolve(), args.plink2.resolve()
    vcf, out = args.vcf.resolve(), args.out.resolve()
    if digest(vcf) != "28ec28eede71d3bfe3ed06a5da1c818924459380ddd1ee16201f334361e345c0":
        raise ValueError("Restore the pinned QTLtools chromosome 22 example")
    out.mkdir(parents=True)
    run([v2, "--vcf", vcf, "--snps-only", "just-acgt", "--max-alleles", "2",
         "--threads", "1", "--make-bed", "--out", "source"], out)
    fam, bim = (metadata(out / ("source." + ext)) for ext in ("fam", "bim"))
    if len(fam) != 358 or len(bim) != 85485 or len({r[1] for r in bim}) != len(bim):
        raise ValueError("Unexpected chr22 panel")
    source = out / "source"
    results = dict(versions=[run([v, "--version"], out).splitlines()[0] for v in (v1,v2)],
                   input_sha256=digest(vcf), samples=len(fam), variants=len(bim), cases={})
    native = [java, "-jar", jar, "plink-tools", "--task", "subset", "--genome-build", "GRCh37",
              "--bfile", source]
    original = ["--bfile", source, "--threads", "1", "--make-bed"]
    plink1 = [v1, *original, "--keep-allele-order", "--allow-no-sex"]
    plink2 = [v2, *original, "--indiv-sort", "none"]
    # One interval covers both endpoints. The second case tests real sample repacking.
    for label, step, start, end in [("interval", 1, 1, 2), ("intersection", 7, 700, 3500)]:
        d = out / label
        d.mkdir()
        low, high = bim[start][3], bim[end][3]
        variants = [i for i in range(0, len(bim), step) if not low <= bim[i][3] <= high]
        samples = list(range(len(fam))) if step == 1 else list(range(1,len(fam),3))
        (d / "mask.txt").write_text(f"22 {low} {high} closed\n", encoding="ascii")
        common = []
        if step > 1:
            keys = [r[1] for r in bim[::step]][::-1] + ["absent"]
            (d / "markers.txt").write_text("\n".join(keys)+"\n", encoding="ascii")
            roster = [fam[i][0]+" "+fam[i][1] for i in samples[::-1]]
            (d / "samples.txt").write_text("\n".join(roster)+"\n", encoding="ascii")
            common = ["--extract","markers.txt","--keep","samples.txt"]
        run([*plink1,*common,"--exclude","range","mask.txt","--out","one"], d)
        run([*plink2,*common,"--exclude","bed1","mask.txt","--out","two"], d)
        run([*native,*common,"--exclude-range","mask.txt","--out","java"], d)
        bed = digest(d / "java/panel.bed")
        for name in ("one", "two", "java/panel"):
            if digest(d / (name+".bed")) != bed:
                raise ValueError(f"{name} genotype or padding mismatch")
            for ext, rows, keep in (("fam",fam,samples),("bim",bim,variants)):
                if metadata(d / (name+"."+ext)) != [rows[i] for i in keep]:
                    raise ValueError(f"{name} {ext} differs")
        if step > 1 and "absent" not in (d / "java/unmatched.tsv").read_text():
            raise ValueError("Partial match was not reported")
        results["cases"][label] = dict(samples=len(samples), variants=len(variants),
                                      excluded_interval=[int(low),int(high)], bed_sha256=bed,
                                      genotypes=len(samples)*len(variants))
    (out / "absent.txt").write_text("absent\n", encoding="ascii")
    results["no_match_exit"] = {}
    for name, command in (("one",plink1),("two",plink2),("native",native)):
        result = subprocess.run([*command,"--extract","absent.txt","--out",name], cwd=out, capture_output=True)
        if result.returncode == 0 or (out / (name+".bed")).exists():
            raise ValueError("An empty panel was accepted")
        results["no_match_exit"][name] = result.returncode
    skip = subprocess.run([*native,"--extract","missing.txt","--out","missing"], cwd=out,capture_output=True)
    for label, expected, token in (("native",2,"FAIL2"),("missing",3,"SKIP3")):
        dest = out / label
        if (any(dest.glob("panel.*")) or token not in (dest / "WARNINGS.md").read_text()
                or json.loads((dest / "analysis-status.json").read_text())["exit_code"] != expected):
            raise ValueError(f"Check warning and no-output policy for {label}")
    if skip.returncode != 3 or b"SKIP3" not in skip.stderr:
        raise ValueError("Missing input must skip")
    results["missing_file_exit"] = skip.returncode
    (out / "checks.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
