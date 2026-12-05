"""Verify packaged Biostrings dispatch, error handling, and the classes exercised by the Gradle tests."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
SOURCES = [
    "src/main/java/org/jlinalg/cli/JLinAlgCli.java", "src/main/java/org/jlinalg/cli/BiostringsCli.java",
    "src/main/java/org/jlinalg/sequence/BiostringsExonGc.java", "src/main/java/org/jlinalg/sequence/BiostringsMotif.java",
    "src/main/java/org/jlinalg/sequence/BiostringsPeptide.java", "src/main/java/org/jlinalg/sequence/BsgenomeGetSeq.java",
    "src/main/java/org/jlinalg/sequence/FastaIndexes.java"
]
TESTS = ["org.jlinalg.cli.BiostringsCliTest", "org.jlinalg.sequence.BiostringsMotifTest",
         "org.jlinalg.sequence.BiostringsPeptideTest", "org.jlinalg.cli.BsgenomeCliTest"]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def verify(args):
    build = args.build.resolve()
    jar, = (build/"cli").glob("*.jar")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    classes = {}
    with ZipFile(jar) as z:
        for name in SOURCES:
            stem = name.removeprefix("src/main/java/").removesuffix(".java")
            base = build/"classes/java/main"
            main = (base/stem).with_suffix(".class")
            members = [main, *sorted(main.parent.glob(main.stem+"$*.class"))]
            for f in members:
                entry = f.relative_to(base).as_posix()
                assert z.read(entry) == f.read_bytes(), entry
                classes[entry] = digest(f)
    passed = {}
    for name in TESTS:
        tests = ET.parse(build/"test-results/test"/("TEST-"+name+".xml")).getroot()
        assert all(int(tests.attrib[k]) == 0 for k in ("failures","errors","skipped"))
        passed[name] = int(tests.attrib["tests"])
        assert passed[name] > 0
    def fixture(name, data):
        p = work/name
        p.write_bytes(data.encode())
        return str(p)
    ref = fixture("chr.fa", ">chr1\nacGtNN\n")
    fixture("chr.fa.fai", "chr1\t6\t6\t6\t7\n")
    ranges = fixture("ranges.tsv", "chrom\tstart\tend\nchr1\t1\t5\nchr1\t5\t6\n")
    bad = fixture("bad.tsv", "chrom\tstart\tend\nchr1\t1\t3\nchr1\t2\t9\n")
    pwm = fixture("matrix.tsv", "base\tp1\tp2\nA\t1\t2\nT\t3\t4\n")
    prot = fixture("proteins.fa", ">iso1\nAAAAAX\n")
    queries = fixture("queries.tsv", "query_id\tprotein_id\tpeptide\nq\tiso1\tAAA\nq\tiso1\tC\n")
    results = {}
    def run(label, command, code, marker):
        result = subprocess.run([args.java, "-jar", str(jar), "biostrings", *command],
                                capture_output=True, text=True)
        assert result.returncode == code and marker in result.stdout+result.stderr, (label, result)
        results[label] = dict(exit=code, checked_message=marker)
    run("help", ["--help"], 0, "peptide-exact")
    gc = ["exon-gc","--fasta",ref,"--ranges",ranges,"--out",str(work/"gc.tsv")]
    run("gc_with_undefined_fraction", gc, 0, "WARNING")
    assert (work/"gc.tsv").read_text().splitlines()[-1].endswith("\tNaN\tNaN")
    before = digest(work/"gc.tsv")
    run("gc_existing_output", gc, 2, "FAIL2")
    assert digest(work/"gc.tsv") == before
    gc_bad = ["exon-gc","--fasta",ref,"--ranges",bad,"--out",str(work/"bad-out.tsv")]
    run("out_of_bounds", gc_bad, 2, "line 3")
    run("missing_index", gc_bad+["--index",str(work/"absent.fai")], 3, "SKIP3")
    run("pwm", ["reverse-complement-pwm","--matrix",pwm,"--out",str(work/"reverse.tsv")], 0, "matrix rows")
    assert (work/"reverse.tsv").read_text() == "base\tp1\tp2\nA\t4\t3\nT\t2\t1\n"
    run("missing_matrix", ["reverse-complement-pwm","--matrix",str(work/"absent"),"--out",str(work/"bad-out.tsv")], 3, "SKIP3")
    peptide = ["peptide-exact","--proteins",prot,"--queries",queries,"--out",str(work/"hits.tsv")]
    run("peptides", peptide, 0, "2 peptide queries")
    hits = (work/"hits.tsv").read_text().splitlines()
    assert len(hits) == 5 and hits[1].endswith("\t1\t3\tmultiple") and hits[-1].endswith("\t\t\tunmatched")
    run("duplicate_flag", peptide+["--queries",queries], 2, "duplicate")
    run("unknown_operation", ["unknown"], 2, "Unknown")
    assert not (work/"bad-out.tsv").exists() and not list(work.glob(".biostrings-*"))
    sources = SOURCES + ["src/test/java/"+name.replace(".","/")+".java" for name in TESTS]
    return dict(jar_sha256=digest(jar), jar_bytes=jar.stat().st_size, passing_tests=passed,
                failures=0, skipped=0, controls=results, sha256_sources={s:digest(ROOT/s) for s in sources},
                sha256_packaged=classes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    report = verify(args)
    with args.report.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
