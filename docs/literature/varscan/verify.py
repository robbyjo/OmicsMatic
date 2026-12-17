"""Check R006 public rates and anonymous controls against a privately supplied VarScan JAR."""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from scipy.stats import hypergeom

PINS = {
    "VarScan.v2.4.6.jar": "e827230b47a96cab035c5c7178e5089921a1e1c8d1e4836a6b02ff88e3a4c2ab",
    "41588_2024_1929_MOESM4_ESM.xlsx": "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"
}
REF = """package net.sf.varscan;
import java.util.*;
public class Reference {
  public static void main(String[] args) {
    var in = new Scanner(System.in);
    while (in.hasNextInt()) {
      int a=in.nextInt(), b=in.nextInt(), c=in.nextInt(), d=in.nextInt();
      double x=VarScan.getSignificance(a+b,c+d);
      double y=VarScan.getSignificance(a,b,c,d);
      String flag=VarScan.strandFilter(a,b,c,d,0.01).split(":")[0];
      System.out.println(x+" "+y+" "+flag);
    }
  }
}
"""


def rows(p):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def invoke(opt, folder, mode, lines):
    src = folder / (mode + ".tsv")
    src.write_text("\n".join(lines) + "\n", encoding="utf-8")
    dest = folder / mode
    cmd = [opt.java, "-jar", opt.jar, "varscan", mode, "--input", src, "--out", dest, "--no-config", "--no-log"]
    subprocess.run(cmd, cwd=folder, capture_output=True, timeout=90, check=True)
    return rows(dest / (mode + ".tsv"))


def reference(opt, folder, controls):
    source = folder / "Reference.java"
    source.write_text(REF, encoding="utf-8")
    runtime = opt.source / "VarScan.v2.4.6.jar"
    compiler = opt.java.with_name("javac" + opt.java.suffix)
    subprocess.run([compiler, "--release", "17", "-cp", runtime, "-d", folder, source],
                   check=True, cwd=folder, timeout=60)
    data = "\n".join(" ".join(map(str, item)) for item in controls)
    result = subprocess.run([opt.java, "-cp", str(folder) + os.pathsep + str(runtime),
                             "net.sf.varscan.Reference"], cwd=folder, input=data, capture_output=True,
                            text=True, timeout=120, check=True)
    return [line.split() for line in result.stdout.splitlines()]


def expected(a, b, c, d):
    # Independent hypergeometric distribution for the first cell.
    model = hypergeom(a+b+c+d, a+c, a+b)
    p = model.sf(a-1)
    if p >= 0.999:
        return float(model.cdf(a)), "left"
    return float(p), "right"


def panel(opt, folder):
    rng = random.Random(61512)
    controls = [(49,49,1,1),(7,7,1,0),(10,4,0,0),(0,0,19,0),(0,1,0,21),
                (41,10,9,1),(45,45,1,9),(2999,1,0,0),(1,2,1,0),(0,0,1000,1000)]
    for n in (14,15,50,99,100,999,1000,1001,2049,10000):
        for alt in sorted({0,1,2,n//50,n//3,n//2,n-1,n}):
            for c in sorted({0,alt//2,alt,rng.randint(0,alt)}):
                a = rng.randint(0,n-alt)
                controls.append((a,n-alt-a,c,alt-c))
    synthetic = []
    upstream = []
    for i, (a,b,c,d) in enumerate(controls):
        synthetic.append((a,b,c,d,i % 5,i % 2,20,i % 21))
        upstream.append((a,b,c,d))
        if a+b < 2:
            upstream.append(((c+d)//2,c+d-(c+d)//2,c,d))
    output = reference(opt, folder, upstream)
    assert len(output) == len(upstream)
    original = iter(output)
    hdr = "id ref_plus ref_minus alt_plus alt_minus other_plus other_minus amplicons below15 " \
          "nonsynonymous in_1000g common_dbsnp142 low_quality_region universal_with_controls noisy_sample"
    lines = [hdr.replace(" ","\t")]
    for i, dims in enumerate(synthetic):
        lines.append(f"v{i}\t" + "\t".join(map(str,dims)) + "\t1\t0\t0\t0\t0\t0")
    result = invoke(opt, folder, "panel", lines)
    assert len(result) == len(controls)
    upstream_error = scipy_error = 0.
    failures = switches = retained = 0
    for idx, (row, (a,b,c,d,u,v,n,low)) in enumerate(zip(result, synthetic)):
        p,q,flag = next(original)
        assert row["id"] == f"v{idx}"
        assert row["strand_filter"] == flag
        failures += flag == "Fail"
        total = a+b+c+d
        depth = total + u+v
        assert int(row["depth"]) == depth
        assert float(row["vaf"]) == (c+d)/depth
        assert int(row["baseline_alt"]) == total//1000
        f, tail = expected(total-total//1000,total//1000,a+b,c+d)
        assert row["evidence_tail"] == tail
        switches += tail == "left"
        r,s = a,b
        if a+b < 2:
            r,s = (c+d)//2,c+d-(c+d)//2
            q = next(original)[1]
        if min(c,d)*10 < c+d:
            g,tail2 = expected(r,s,c,d)
        else:
            g,tail2,q = 1.,"untested","1"
        assert row["strand_tail"] == tail2
        switches += tail2 == "left"
        x,y = float(row["evidence_p"]),float(row["strand_p"])
        upstream_error = max(upstream_error,abs(x-float(p)),abs(y-float(q)))
        scipy_error = max(scipy_error,abs(x-f),abs(y-g))
        reject = (depth < 15 or (c+d)/depth < .02 or
                  (min(a+c+u,b+d+v) > 0 and min(c,d) == 0 and c+d > 0))
        decision = "gene_not_evaluable" if low/n >= .85 else "excluded" if reject else "retained_for_review"
        assert row["review"] == decision
        retained += decision == "retained_for_review"
    assert upstream_error < 1e-14 and scipy_error < 1e-8, (upstream_error,scipy_error)
    return dict(rows=len(result), maximum_reference_difference=upstream_error,
                maximum_scipy_difference=scipy_error, tail_switches=switches,
                strand_failures=failures, retained_for_review=retained)


def cohort(opt, folder):
    f = opt.source / "41588_2024_1929_MOESM4_ESM.xlsx"
    with zipfile.ZipFile(f) as z:
        ss = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        data = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    assert len(data) == 165
    lines = ["id\talliance\tbeataml"]
    expected_counts = {}
    incompatible = {"alliance":[], "beataml":[]}
    for i, row in enumerate(data[2:164],3):
        cells = row.findall("{*}c")
        label = ss[int(cells[0].findtext("{*}v"))]
        values = [f"t{i}"]
        for field,size,cell in zip(("alliance","beataml"),(100,323),cells[1:3]):
            rate = float(cell.findtext("{*}v"))
            values.append(f"{rate:.4f}")
            counts = [k for k in range(size+1) if f"{k/size:.4f}" == values[-1]]
            if not counts:
                incompatible[field].append(label)
            expected_counts[(values[0],field)] = str(counts[0]) if counts else "NA"
        lines.append("\t".join(values))
    result = invoke(opt, folder, "cohort", lines)
    assert len(result) == 162
    actual = {(r["id"],key):r[key+"_compatible_count"] for r in result for key in incompatible}
    assert actual == expected_counts
    return dict(table=1, rows=len(result), checked=len(actual), incompatible=incompatible)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "source", "out"):
        parser.add_argument("--"+name, type=lambda p: Path(p).resolve(), required=True)
    opt = parser.parse_args()
    for file, sha in PINS.items():
        assert hashlib.sha256((opt.source / file).read_bytes()).hexdigest() == sha, file
    with tempfile.TemporaryDirectory() as folder:
        report = dict(jar_sha256=hashlib.sha256(opt.jar.read_bytes()).hexdigest(),
                      source_sha256=PINS, panel=panel(opt,Path(folder)), cohort=cohort(opt,Path(folder)),
                      scope="Synthetic human panel statistics and public cohort rates. No original individual panel counts.")
    with opt.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
