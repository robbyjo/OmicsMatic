#!/usr/bin/env python3
"""Self-contained synthetic hard-call QC check. Usage: python stress.py JAVA JAR EMPTY_DIRECTORY"""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def main(java, jar, root):
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    root.mkdir()
    n = 8197
    excluded = {2, 3, 4}
    final = n - len(excluded)
    # S0 is at 10% overall and S1 has exactly 50% missing on chromosome 1.
    missing = [{j for j in range(1000) if j % 10 == 0}, set(range(25)),
               {j for j in range(1000) if j % 10 == 0} | {1}, set(range(26)), set(range(121))]
    fam = [f"F S{i} 0 0 1 -9\n" for i in range(n)]
    (root/"panel.fam").write_text("".join(fam), encoding="ascii")
    (root/"panel.bim").write_text("".join(f"{1+j//50} v{j} 0 {1+j} A G\n" for j in range(1000)), encoding="ascii")
    (root/"cohort.tsv").write_text("fid\tiid\tinclude\tgroup\n" +
                                  "".join(f"F\tS{i}\tyes\tcontrol\n" for i in range(n)), encoding="ascii")
    bed = bytearray(b"\x6c\x1b\x01")
    for j in range(1000):
        row = bytearray([0xe8 if j != 999 else 0xaa]) * (n//4)
        row.append(0 if j != 999 else 2)
        for i, lost in enumerate(missing):
            if j in lost:
                shift = 2*(i%4)
                row[i//4] = (row[i//4] & ~(3 << shift)) | (1 << shift)
        bed.extend(row)
    (root/"panel.bed").write_bytes(bed)
    cmd = [java, "-Xmx192m", "-jar", str(jar), "plink-tools", "--task", "qc", "--engine", "native",
           "--bfile", str(root/"panel"), "--samples", str(root/"cohort.tsv"), "--out", str(root/"qc"),
           "--genome-build", "GRCh38", "--chromosome-scope", "autosomes", "--qc-order", "samples-then-variants",
           "--unresolved-alleles", "exclude", "--maximum-sample-missing", "0.1",
           "--maximum-chromosome-sample-missing", "0.5", "--maximum-variant-missing", "0.05",
           "--minimum-maf", "0.01", "--minimum-mac", "0", "--frequency-population", "founders",
           "--hwe-mode", "exact", "--hwe-p", "1e-300", "--hwe-k", "0.4", "--hwe-population", "all",
           "--hwe-founders", "founders", "--hwe-unreportable", "exclude", "--final-check", "fail",
           "--no-log", "--no-config"]
    subprocess.run(cmd, check=True, cwd=root, timeout=150, capture_output=True)
    out = root/"qc"
    assert (out/"genotypes.fam").read_text() == "".join(fam[i] for i in range(n) if i not in excluded)
    assert (out/"genotypes.bim").read_text() == (root/"panel.bim").read_text()
    decisions = rows(out/"sample-decisions.tsv")
    assert [s["decision"] for s in decisions[:5]] == [
        "RETAINED", "RETAINED", "SAMPLE_MISSINGNESS", "CHROMOSOME_MISSINGNESS",
        "SAMPLE_MISSINGNESS;CHROMOSOME_MISSINGNESS"]
    # Independent decoder verifies all calls, also exercising a non-multiple-of-four subset.
    raw = (out/"genotypes.bed").read_bytes()
    width = (final + 3)//4
    assert len(raw) == 3 + 1000*width and raw[:3] == bed[:3]
    for j in range(1000):
        row = raw[3+j*width:3+(j+1)*width]
        for i in range(final):
            source = i if i < 2 else i + 3
            expected = 2 if j == 999 else (0,2,2,3)[source%4]
            if source < 2 and j in missing[source]:
                expected = 1
            assert ((row[i//4] >> (2*(i%4))) & 3) == expected
    # The all-heterozygote tail includes low-heterozygosity configurations of smaller mass.
    # Enumerate them independently with exact integer weights.
    observed = 2**final
    weight = math.comb(final, final//2)
    tail = 0
    for het in range(0, final+1, 2):
        if weight <= observed:
            tail += weight
        weight = weight*(final-het)**2//((het+1)*(het+2))
    expected_logp = math.log(tail) - math.log(math.comb(2*final,final))
    result = rows(out/"hwe-native.tsv")[-1]
    assert result["variant"] == "v999" and result["stage"] == "final"
    assert float(result["p"]) == 0 and abs(float(result["log_p"]) - expected_logp) < 1e-9
    assert float(result["log_threshold"]) < expected_logp and "underflow" in (out/"WARNINGS.md").read_text()
    assert not (out/"work").exists() and not rows(out/"final-threshold-violations.tsv")
    print(json.dumps(dict(samples=n, retained=final, cells_checked=final*1000, heap_mib=192, synthetic=True,
                          chromosomes=20, panel_sha256=hashlib.sha256(bed).hexdigest(),
                          retained_sha256=hashlib.sha256(raw).hexdigest(), extreme_log_p=expected_logp)))

if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve())
