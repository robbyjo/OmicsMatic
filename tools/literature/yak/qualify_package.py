"""Exercise the packaged Yak entry points on small, auditable IO and failure cases."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def qualify(java, jar, suite, tests, producer):
    suite.mkdir(parents=True, exist_ok=False)
    with zipfile.ZipFile(jar) as pack:
        assert pack.read("META-INF/licenses/yak.txt") == Path("src/main/resources/META-INF/licenses/yak.txt").read_bytes()
    results = {}

    def run(label, op, args, code, message=None):
        out = suite / label
        proc = subprocess.run([str(java), "-jar", str(jar), "yak", op, *map(str, args), "--out", str(out)],
                              capture_output=True, text=True, check=False, timeout=180)
        assert proc.returncode == code, (label, proc.returncode, proc.stderr[-1200:])
        status = json.loads((out / "analysis-status.json").read_bytes())
        assert status["exit_code"] == code
        if message:
            assert message in (out / "WARNINGS.md").read_text() and message in proc.stderr
        if code:
            assert not (out / "counts.yak").exists() and not (out / "trioeval.tsv").exists()
        results[label] = {"exit": code, "status": status["status"]}
        return out

    father = suite / "father.fa"
    father.write_text(">father\n" + "A" * 2000 + "\n", encoding="ascii")
    mother = suite / "mother.fastq.gz"
    with gzip.open(mother, "wt") as f:
        f.write("@mother\n" + "C" * 90 + "\n" + "C" * 90 + "\n+\n" + "I" * 180 + "\n")
    assembly = suite / "child.fa"
    assembly.write_text(">child\n" + "A" * 10 + "N" + "C" * 7 + "\n", encoding="ascii")
    p = run("paternal-exact", "count", ["--reads", father, "--k", 3], 0) / "counts.yak"
    m = run("maternal-bloom", "count", ["--reads", mother, "--k", 3, "--bloom-bits", 20,
                                       "--recount-reads", mother], 0) / "counts.yak"
    trio = ["--paternal", p, "--maternal", m, "--assembly", assembly]
    r = run("trioeval", "trioeval", [*trio, "--errors", "true"], 0)
    records = (r / "trioeval.tsv").read_text().splitlines()
    assert records[-3:] == ["W\t1\t4\t0.250000", "H\t2\t5\t0.400000", "N\t3\t2\t0.400000"]
    assert any(x.startswith("E\tchild\t") for x in records) and sum(x.startswith("F\t") for x in records) == 2
    r = run("zero-information", "trioeval", [*trio, "--min-streak", "100"], 0, "denominator is zero")
    assert (r / "trioeval.tsv").read_text().splitlines()[-3:] == ["W\t0\t0\t-nan", "H\t0\t0\t-nan", "N\t0\t0\t-nan"]
    run("wide-hash", "count", ["--reads", father, "--k", 63], 0, "collisions")
    run("missing-reads", "count", ["--reads", suite / "missing"], 3, "SKIP3")
    run("missing-runtime-count", "count-original", ["--reads", father, "--executable", suite / "no-yak"], 3, "SKIP3")
    run("missing-runtime-trioeval", "trioeval-original", [*trio, "--executable", suite / "no-yak"], 3, "SKIP3")
    broken = suite / "truncated.yak"
    broken.write_bytes(p.read_bytes()[:-5])
    run("corrupt-database", "trioeval", ["--paternal", broken, "--maternal", m, "--assembly", assembly], 2, "FAIL2")
    fastq = suite / "malformed.fastq"
    fastq.write_text("@bad\nACGT\n+\n!\n", encoding="ascii")
    run("malformed-fastq", "count", ["--reads", fastq], 2, "FASTQ")
    run("second-pass-requires-bloom", "count", ["--reads", father, "--recount-reads", mother], 2, "--bloom-bits")
    help_result = subprocess.check_output([str(java), "-jar", str(jar), "yak", "--help"], text=True)
    assert all(s in help_result for s in ("count-original", "trioeval-original", "--paternal", "--bloom-bits"))
    suites = [ET.parse(p).getroot() for p in sorted(tests.glob("TEST-*Yak*Test.xml"))]
    assert len(suites) == 2 and all(int(s.get(k,"0")) == 0 for s in suites for k in ("errors","failures","skipped"))
    report = {"status":"PASS", "jar_sha256":digest(jar), "jar_bytes":jar.stat().st_size, "source_commit":producer,
              "java": subprocess.run([str(java),"-version"], capture_output=True,text=True,check=True).stderr.splitlines()[0],
              "tests": {s.get("name"):int(s.get("tests")) for s in suites}, "windows_packaged_cases":results,
              "normal_entry_point":"java -jar omicsmatic.jar yak", "github_actions_used":False}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","suite","tests","report"): parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--producer",required=True)
    opts = parser.parse_args()
    report = qualify(opts.java.resolve(), opts.jar.resolve(), opts.suite.resolve(), opts.tests, opts.producer)
    opts.report.parent.mkdir(parents=True,exist_ok=True)
    opts.report.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,sort_keys=True))
