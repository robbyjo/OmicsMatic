# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a synthetic 90-donor tissue from STAR-style alignments through SIRI to ALT-count association."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile


def check(args, folder):
    def launch(op, *flags):
        dest = folder / op
        subprocess.run([args.java, "-jar", args.jar, "study-stats", op, *flags, "--out", dest,
                        "--no-log", "--no-config"], check=True)
        return dest

    def single(path):
        with path.open(encoding="utf8", newline="") as f:
            row, = csv.DictReader(f, delimiter="\t")
            return row

    samples, dosage, values = [], [], []
    gtf = folder / "a.gtf"
    gtf.write_text("".join(f'chr1\tsynthetic\texon\t{x}\t{y}\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                          for x, y in [(1, 100), (251, 500)]))
    for i in range(90):
        sample = f"donor{i:03}"
        samples.append(sample)
        genotype = i % 3
        dosage.append(genotype)
        inclusion = 6 + genotype*8 + (i//3) % 7
        skipping = 36-inclusion
        values.append(inclusion/(inclusion+2*skipping))
        with (folder / (sample+".sam")).open("w", encoding="ascii") as f:
            f.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:500\n")
            for j in range(36):
                cigar = "100M" if j < inclusion else "50M150N50M"
                f.write(f"r{j}\t0\tchr1\t51\t60\t{cigar}\t*\t0\t0\t{'A'*100}\t*\tNH:i:1\n")
    roster = folder / "input.tsv"
    roster.write_text("sample\talignment\n"+"".join(f"{s}\t{s}.sam\n" for s in samples))
    siri = launch("siri", "--input", roster, "--length", "100", "--read", "S", "--lib", "second",
                  "--anchor", "8", "--gtf", gtf)
    fractions = single(siri / "intron.U.txt")["PI_Junction"].split(",")
    assert len(fractions) == 90 and all(abs(float(s)-v) < 1e-14 for s, v in zip(fractions, values, strict=True))
    calls, mask = folder / "genotypes.tsv", folder / "indels.bed"
    mask.write_text("chr1\t0\t100\nchr1\t250\t251\n")
    calls.write_text("chrom\tpos\tid\tref\talt\t"+"\t".join(reversed(samples))+"\n"+
                     "".join(f"chr1\t{pos}\t{id_}\tA\tG\t"+"\t".join(map(str, reversed(dosage)))+"\n"
                             for pos, id_ in [(176, "near"), (2000, "far")]))
    scan = launch("retention-qtl", "--source", "siri", "--input", siri/"intron.PI.txt", "--measure", "junction",
                  "--samples", siri/"samples.tsv", "--genotypes", calls, "--indels", mask)
    lead = single(scan / "leads.tsv")
    assert lead["variant"] == "near" and lead["minimum_p_ties"] == "2" and lead["status"] == "ok"
    slope = sum((g-1)*y for g, y in zip(dosage, values, strict=True))/60
    with (scan / "fits.tsv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 2 and all(math.isclose(float(r["beta"]), slope, rel_tol=1e-12) for r in rows)
    assert float(lead["p"]) < 1e-5
    for bad_chrom in ("chr1", "chr2"):
        duplicate = folder / ("repeated-" + bad_chrom + ".tsv")
        duplicate.write_text(calls.read_text().replace("chr1\t2000\tfar", bad_chrom + "\t2000\tnear"))
        dest = folder / ("failed-" + bad_chrom)
        proc = subprocess.run([args.java, "-jar", args.jar, "study-stats", "retention-qtl", "--source", "siri",
                               "--input", siri/"intron.PI.txt", "--measure", "junction", "--samples", siri/"samples.tsv",
                               "--genotypes", duplicate, "--indels", mask, "--out", dest, "--no-log", "--no-config"])
        assert proc.returncode == 2 and "Repeated variant ID" in (dest/"WARNINGS.md").read_text()
        assert not list(dest.glob("*.tsv"))
    return dict(duplicate_ids_rejected=2, synthetic_donors=len(samples), alignments=90*36, lead=lead["variant"], ties=2,
                slope=slope, native_slope=float(rows[0]["beta"]), p=float(lead["p"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("java")
    parser.add_argument("jar", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        result = check(args, Path(tmp))
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
