"""Exercise the public MAPS CLI on a fresh directory and bind the results to the shipped JAR."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tsv(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def validate(java, jar, root, reports, upstream_python=None, upstream_r=None):
    root.mkdir(parents=True, exist_ok=False)
    book = {}
    def run(name, operation, opts, code):
        out = root / name
        cmd = [java, "-jar", jar, "maps", operation, *map(str, opts), "--out", out]
        result = subprocess.run(list(map(str, cmd)), capture_output=True, text=True, timeout=180)
        assert result.returncode == code, (name, result.returncode, result.stderr)
        record = json.loads((out / "analysis-status.json").read_bytes())
        assert record["exit_code"] == code and (out / "manifest.yaml").is_file()
        if code in (2,3):
            marker = "FAIL2" if code == 2 else "SKIP3"
            assert marker in result.stderr and marker in (out / "WARNINGS.md").read_text()
            assert not list(out.glob("*.bedpe"))
        book[name] = record
        return out

    anchors = root / "input.bed"
    features = root / "features.tsv"
    anchors.write_text("chr1\t100\t200\nchr1\t3100\t3200\n")
    features.write_text("".join(f"chr1\t{i*1000}\t{(i+1)*1000}\t{800+i}\t0.4\t0.9\n" for i in range(8)))
    long = root / "sample.chr1.long.intra.bedpe"
    pairs = [(0,3),(3,0),(2,0),(2,4),(0,0),(0,7)]
    long.write_text("".join(f"chr1\t{x*1000+10}\t{x*1000+30}\tchr1\t{y*1000+10}\t{y*1000+30}\n" for x,y in pairs))
    (root / "sample.chr1.shrt.vip.bed").write_text("chr1\t1\t5\ta\nchr1\t3200\t3230\tb\n")
    prep = ["--dataset","sample","--bin-size","1000","--range","4000","--autosomes","1",
            "--peaks",anchors,"--features",features,"--long-dir",root,"--short-dir",root]
    native = run("prepare-native","prepare",prep,0)
    def qc(out):
        return [(f[0], int(f[1])) for f in (l.split("\t") for l in (out / "sample.maps.qc").read_text().splitlines())]
    assert qc(native) == [("AND_set",2),("XOR_set",1),("NOT_set",3)]
    plus = tsv(native / "reg_raw.chr1.sample.1k.and")
    assert len(plus) == 1 and float(plus[0]["count"]) == 2 and int(float(plus[0]["bin2_mid"])) == 3000
    if upstream_python:
        original = run("prepare-original","prepare-original",[*prep,"--python",upstream_python],0)
        assert qc(original) == qc(native)
        for group in ("and","xor"):
            for a,b in zip(tsv(native/f"reg_raw.chr1.sample.1k.{group}"),tsv(original/f"reg_raw.chr1.sample.1k.{group}"), strict=True):
                for col in ("count","bin1_mid","bin2_mid","dist","logdist","logShortCount"):
                    assert abs(float(a[col])-float(b[col])) < 1e-12

    manifest = root / "fits.tsv"
    manifest.write_text("chromosome\tset\tpath\nchr1\tAND\tand.fit\nchr1\tXOR\txor.fit\n")
    header = "bin1_mid bin2_mid count dist chr expected2 ratio2 p_val_reg2 fdr\n"
    (root/"and.fit").write_text(header+"1 1000 20000 15 19 chr1 5 3 0.0001 0.0003\n"
                               +"2 50000 80000 20 30 chr1 5 4 0.00000001 0.0000005\n")
    (root/"xor.fit").write_text(header+"1 2000 21000 18 19 chr1 6 3 0.00005 0.0002\n")
    call = run("fitted-native","call-peaks",["--fits",manifest,"--bin-size","1000"],0)
    bed = tsv(call / "sig3Dinteractions.bedpe")
    assert len(bed)==3 and len(bed[0])==14
    assert sorted(r["ClusterType"] for r in bed)==["BroadPeak","BroadPeak","Singleton"]
    assert sum(int(r["ClusterSummit"]) for r in bed)==2
    for r in bed:
        assert int(r["end1"])-int(r["start1"])==int(r["end2"])-int(r["start2"])==1000
    ps = ["--peaks",call/"peaks.tsv","--bin-size","1000"]
    formatted = run("format-native","format-peaks",ps,0)
    assert tsv(formatted/"sig3Dinteractions.bedpe")==bed
    if upstream_r:
        original=run("format-original","format-peaks-original",[*ps,"--rscript",upstream_r],0)
        rr=tsv(original/"sig3Dinteractions.bedpe")
        for r,s in zip(bed,rr,strict=True):
            for k in r:
                if k in ("chr1","chr2","ClusterLabel","ClusterType"): assert r[k]==s[k]
                else: assert abs(float(r[k])-float(s[k])) < 1e-10
    missing=root/"no-such-runtime"
    run("missing-r","format-peaks-original",[*ps,"--rscript",missing],3)
    run("missing-python","prepare-original",[*prep,"--python",missing],3)
    fitargs=["--dataset","sample.1k","--reg-dir",native,"--bin-size","1000","--autosomes","1","--rscript",missing]
    run("missing-fit-r","fit-call-original",fitargs,3)
    run("missing-input","format-peaks",["--peaks",root/"absent","--bin-size","1000"],3)
    run("unusable-input","format-peaks",["--peaks",anchors,"--bin-size","1000"],2)
    none=root/"none.fit"; none.write_text(header+"1 1000 4000 2 3 chr1 1 2 0.3 0.7\n")
    (root/"zero.fit").write_bytes(none.read_bytes())
    nm=root/"none.tsv"; nm.write_text("chromosome\tset\tpath\nchr1\tAND\tnone.fit\nchr1\tXOR\tzero.fit\n")
    a=run("no-significant-contacts","call-peaks",["--fits",nm,"--bin-size","1000"],0)
    assert (a/"WARNINGS.md").exists() and not (a/"sig3Dinteractions.bedpe").exists()
    test_counts={}
    for xml in sorted(reports.glob("TEST-*Maps*Test.xml")):
        suite=ET.parse(xml).getroot()
        assert all(int(suite.get(key,0))==0 for key in ("failures","errors","skipped"))
        test_counts[suite.get("name")]=int(suite.get("tests"))
    assert len(test_counts)>=2
    with ZipFile(jar) as archive:
        files=["MAPS.py","make_maps_runfile.py","MAPS_regression_and_peak_caller.r","MAPS_peak_formatting.r"]
        resources={n:hashlib.sha256(archive.read("org/jlinalg/omics/maps/"+n)).hexdigest() for n in files}
        assert b"GNU GENERAL PUBLIC LICENSE" in archive.read("META-INF/licenses/maps.txt")
    return dict(status="PASS",jar_sha256=checksum(jar),jar_bytes=jar.stat().st_size,tests=test_counts,
                packaged_cases=book,upstream_script_sha256=resources,github_actions_used=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["java","jar","out","tests","report"]: p.add_argument("--"+key,required=True,type=Path)
    p.add_argument("--python",type=Path); p.add_argument("--rscript",type=Path)
    a=p.parse_args()
    result=validate(a.java.resolve(),a.jar.resolve(),a.out.resolve(),a.tests,a.python,a.rscript)
    with a.report.open("x",encoding="utf-8") as out: json.dump(result,out,indent=2);out.write("\n")
    print(json.dumps(result))
