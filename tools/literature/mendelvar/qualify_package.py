"""Check the packaged GWAS commands, dependency diagnostics and the local JUnit results."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(java, jar, stage, tests, root):
    stage.mkdir()
    prefix = [str(java), "-jar", str(jar.resolve()), "mendelvar"]
    commands = ("overlap", "review", "original-overlap", "study")

    def run(*args):
        return subprocess.run([*prefix, *map(str,args), "--no-config", "--no-log"],
                              capture_output=True, text=True, encoding="utf8", errors="replace")

    help_hashes = {}
    for command in commands:
        reply = run(command, "--help")
        if reply.returncode or "mendelvar "+command not in reply.stdout:
            raise ValueError(f"{command} help failed: {reply.stderr}")
        help_hashes[command] = hashlib.sha256(reply.stdout.encode()).hexdigest()

    intervals = stage / "example intervals.tsv"
    annotations = stage / "example annotations.tsv"
    fields = ["genome_build", "annotation_version", "chrom", "gene_start", "gene_end", "strand",
              "gene_name", "alias_symbol", "hgnc_id", "Ensembl_gene_id", "disease_name"]
    with annotations.open("x", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerow(["GRCh38","fixture-1","1",105,110,"+","A","AA","HGNC:1","ENSG1","Thyroid disease"])
        writer.writerow(["GRCh38","fixture-1","1",315,320,"-","B","BB","HGNC:2","ENSG2","Other condition"])
    intervals.write_text("genome_build\tID\tchrom\tinterval_start\tinterval_end\nGRCh38\tlead-1\t1\t100\t120\n",
                         encoding="utf8")
    opts = ["--genome-build","GRCh38","--annotation-version","fixture-1"]
    present = stage / "native with spaces"
    result = run("overlap","--intervals",intervals,"--annotations",annotations,*opts,
                 "--gene-upstream","0","--gene-downstream","0","--out",present)
    if result.returncode:
        raise ValueError(f"Overlap failed: {result.stdout} {result.stderr}")
    with (present/"disease_overlap.txt").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1 or rows[0]["ID"] != "lead-1" or rows[0]["gene_name"] != "A":
        raise ValueError("The positive control did not select the expected locus and gene")
    cases = {}
    options = ["--annotations",annotations,*opts]
    for name, flags, expected in (
            ("missing_intervals", ["--intervals",stage/"absent.tsv",*options], 3),
            ("mismatched_build", ["--intervals",intervals,"--annotations",annotations,
                                  "--genome-build","GRCh37","--annotation-version","fixture-1"], 2)):
        output = stage/name
        response = run("overlap", *flags, "--out", output)
        warning = output/"WARNINGS.md"
        if response.returncode != expected or ("SKIP3" if expected == 3 else "FAIL2") not in warning.read_text(encoding="utf8"):
            raise ValueError(f"Incorrect {name} behavior: {response.returncode} {response.stderr}")
        if (output/"disease_overlap.txt").exists():
            raise ValueError(f"Unexpected result after {name}")
        cases[name] = dict(exit_code=response.returncode, warnings_sha256=sha(warning))

    reports = {}
    for file in sorted(tests.glob("TEST-*MendelVar*.xml")):
        suite = ET.parse(file).getroot()
        counts = {field:int(suite.get(field,"0")) for field in ("tests","failures","errors","skipped")}
        if not counts["tests"] or any(counts[field] for field in ("failures","errors","skipped")):
            raise ValueError(f"Failed or incomplete {file}: {counts}")
        reports[suite.get("name")] = counts
    if not reports:
        raise ValueError("Missing MendelVar JUnit reports")
    packaged = {}
    with zipfile.ZipFile(jar) as archive:
        for resource in sorted(p for p in archive.namelist() if p.startswith("org/jlinalg/mendelvar/") and not p.endswith("/")):
            digest = hashlib.sha256(archive.read(resource)).hexdigest()
            if digest != sha(root/"src/main/resources"/resource):
                raise ValueError(f"Source and JAR differ: {resource}")
            packaged[resource] = digest
    return dict(status="PASS", jar_sha256=sha(jar), help=help_hashes, tests=reports,
                positive_overlap_rows=len(rows), example_output_sha256=sha(present/"disease_overlap.txt"),
                warning_cases=cases, packaged_resources=packaged)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java","jar","stage","tests","root","receipt"):
        parser.add_argument("--"+arg, type=Path, required=True)
    args = parser.parse_args()
    result = verify(args.java,args.jar,args.stage,args.tests,args.root)
    with args.receipt.open("x", encoding="utf8") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
