"""Check original VarDictJava calls, strand tests and VCF conversion on released Colo829 controls."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

from references import FILES, verify
from setup_runtime import COMMIT, SHA, probe

TUMOR = "Colo829-18_S3-sort"
NORMAL = "Colo829-19_S4-sort"
REGIONS = {"single": (9922, 10122), "paired": (755917, 756517), "amplicon": (933866, 934466)}
EXPECTED = {"single": "Simple", "paired": "Somatic", "amplicon": "Amplicon"}
MODES = ["single", "paired", "amplicon", "p036"]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def execute(argv, output, errors, stdin=None):
    with output.open("xb") as out, errors.open("xb") as err:
        if stdin:
            with stdin.open("rb") as src:
                subprocess.run(argv, stdin=src, stdout=out, stderr=err, timeout=600, check=True)
        else:
            subprocess.run(argv, stdout=out, stderr=err, timeout=600, check=True)


def prepare(src, work):
    work.mkdir(parents=True, exist_ok=False)
    fa = work / "chr1.fa"
    with gzip.open(src / "chr1.fa.gz", "rb") as ref, fa.open("xb") as out:
        shutil.copyfileobj(ref, out, 2**20)
    assert sha(fa) == "0c19925c13b1312f0cbdc2b804f62da260345589b8f9e8ad655abfb5d6e99338"
    subprocess.run(["samtools", "faidx", fa], check=True)
    assert (work / "chr1.fa.fai").read_text().split() == ["chr1", "249250621", "6", "50", "51"]
    count = total = 0
    for line in (src / "hg19.fa.csv").read_text().splitlines():
        chrom, start, end, sequence = line.split(",")
        if chrom == "chr1":
            recovered = subprocess.check_output(["samtools", "faidx", fa, f"chr1:{start}-{end}"]).splitlines()[1:]
            assert b"".join(recovered).upper() == sequence.upper().encode("ascii")
            count += 1
            total += len(sequence)
    assert (count, total) == (4, 88449)
    beds = []
    for m, (start, end) in REGIONS.items():
        bed = f"chr1\t{start}\t{end}\ttestbed"
        beds.append(bed)
        if m == "amplicon":
            bed += f"\t0\t.\t{start}\t{end}"
        (work / (m + ".bed")).write_text(bed + "\n")
    (work / "p036.bed").write_text("\n".join(beds) + "\n")


def vcf(path):
    headers, variants = [], []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            headers.append(line)
        else:
            variants.append(line.split("\t"))
    assert headers[-1].startswith("#CHROM\t") and all(len(v) == len(headers[-1].split("\t")) for v in variants)
    return headers, variants


def describe_vcf(path):
    headers, calls = vcf(path)
    counts = Counter()
    fields = set()
    samples = headers[-1].split("\t")[9:]
    for call in calls:
        fields.update(call[8].split(":"))
        info = {k.split("=")[0] for k in call[7].split(";")}
        counts["non_snv_rows"] += int(len(call[3]) > 1 or len(call[4]) > 1)
        counts["msi_and_msilen_rows"] += int({"MSI", "MSILEN"} <= info)
        counts["pass_rows"] += int(call[6] == "PASS")
    return dict(records=len(calls), samples=samples, format_fields=sorted(fields), **counts,
                upstream_source_headers=[k for k in headers if k.startswith("##source=")])


def run_original(src, work, home):
    prepare(src, work)
    bin_dir = home / "bin"
    tumor = str(src / (TUMOR + ".bam"))
    tumor_normal = tumor + "|" + str(src / (NORMAL + ".bam"))
    common = ["-z", "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-G", work / "chr1.fa"]
    gold = work / "upstream-gold"
    gold.mkdir()
    calibration = {}
    for m in REGIONS:
        extra = ["-a", "10:0.95", "-D"] if m == "amplicon" else (["-p"] if m == "single" else [])
        raw = gold / (m + ".tsv")
        execute([bin_dir / "VarDict", work / (m + ".bed"), "-b", tumor_normal if m == "paired" else tumor,
                 *extra, *common], raw, gold / (m + ".log"))
        expected = (src / (EXPECTED[m] + ".expected.txt")).read_text().splitlines()[1:]
        assert raw.read_text().splitlines() == expected, "Mismatch against the release gold " + m
        calibration[m] = dict(original_rows=len(expected), fields_per_row=sorted({len(v.split("\t")) for v in expected}),
                              all_ordered_values_match=True)

    controls = {}
    for m in MODES:
        out = work / ("direct-" + m)
        out.mkdir()
        study = m == "p036"
        paired = m == "paired"
        af = "0.000000000000001" if study else "0.01"
        caller = [bin_dir / "VarDict", "-N", TUMOR, "-b", tumor_normal if paired else tumor, *common,
                  "-f", af, "-th", "1"]
        if study:
            caller.extend(["-p", "-P", "0", "-Q", "10", "-r", "1", "-m", "9999"])
        if m == "amplicon":
            caller.extend(["-a", "10:0.95"])
        bed = work / (m + ".bed")
        calls, strand, final = [out / n for n in ("calls.tsv", "strand.tsv", "variants.vcf")]
        execute([*caller, bed], calls, out / "caller.log")
        r = ["Rscript", "--vanilla", bin_dir / ("testsomatic.R" if paired else "teststrandbias.R")]
        if study:
            r.append(TUMOR + ".vardict.vcf.raw.gz")
        execute(r, strand, out / "strand.log", calls)
        if study:
            opts = ["-N", TUMOR, "-E", "-f", "0.0000000000000001", "-r", "1", "-m", "10",
                    "-p", "1", "-Q", "10", "-d", "1", "-v", "1", "-P", "0"]
        elif paired:
            opts = ["-N", TUMOR + "|" + NORMAL, "-f", af]
        else:
            opts = ["-N", TUMOR, "-E", "-f", af]
        converter = ["perl", bin_dir / ("var2vcf_paired.pl" if paired else "var2vcf_valid.pl"), *opts]
        execute(converter, final, out / "vcf.log", strand)
        summary = describe_vcf(final)
        summary.update(caller_rows=len(calls.read_text().splitlines()), strand_rows=len(strand.read_text().splitlines()))
        if not study:
            # Independent secondary contrast: the optional Java Fisher routine
            # in the released caller bypasses the R step. Record differences.
            jraw, jvcf = out / "experimental-fisher.tsv", out / "experimental-fisher.vcf"
            execute([*caller, "--fisher", bed], jraw, out / "experimental-fisher.log")
            execute(converter, jvcf, out / "experimental-fisher-converter.log", jraw)
            _, left = vcf(final)
            _, right = vcf(jvcf)
            keys = lambda rows: [(v[0], v[1], v[3], v[4]) for v in rows]
            summary["experimental_fisher"] = dict(records=len(right), same_ordered_variant_keys=keys(left) == keys(right),
                identical_vcf_bytes=final.read_bytes() == jvcf.read_bytes(),
                exact_matching_records=sum(x == y for x, y in zip(left, right)),
                filter_disagreements=(sum(x[6] != y[6] for x, y in zip(left, right)) if keys(left) == keys(right) else None))
        controls[m] = summary
    return dict(release="1.8.3", release_commit=COMMIT, archive_sha256=SHA, source_gold=calibration,
        chr1_bases=249250621, upstream_thin_segments=4, upstream_thin_base_comparisons=88449,
        control_scope="Author-distributed public Colo829 BAM fixture. P036 profile is a calibration on these inputs.",
        modes=controls)


def check_packaged(src, work, home, jar, report):
    out = work / ("packaged-" + sha(jar)[:16])
    out.mkdir()
    result = json.loads((work / "original.json").read_text())
    for m in MODES:
        folder = out / m
        cmd = ["java", "-jar", jar, "vardict", "call", "--runtime", home, "--mode", "single" if m == "p036" else m,
               "--bam", src/(TUMOR + ".bam"), "--sample", TUMOR, "--reference", work/"chr1.fa", "--bed",
               work/(m + ".bed"), "--out", folder, "--threads", "1"]
        if m == "paired":
            cmd += ["--normal-bam", src/(NORMAL + ".bam"), "--normal-sample", NORMAL]
        if m == "p036":
            cmd += ["--profile", "p036"]
        execute(cmd, out / (m + ".stdout"), out / (m + ".stderr"))
        original = work / ("direct-" + m)
        run = json.loads((folder/"results/run.json").read_text())
        direct = original / "variants.vcf"
        delivered = folder / "results/variants.vcf"
        expected = result["modes"][m]
        assert direct.read_bytes() == delivered.read_bytes(), "Full VCF differs for " + m
        assert sha(direct) == run["outputs_sha256"]["variants.vcf"]
        assert run["caller_tsv_sha256"] == sha(original/"calls.tsv") and run["caller_rows"] == expected["caller_rows"]
        assert run["fisher_tsv_sha256"] == sha(original/"strand.tsv") and run["fisher_rows"] == expected["strand_rows"]
        assert run["vcf_records"] == expected["records"]
        assert run["status"] == "completed" and run["warnings"] == [], "Review source-stage diagnostics for " + m
        expected.update(caller_tsv_bytes_match=True, strand_tsv_bytes_match=True, all_vcf_bytes_match=True,
                        packaged_status=run["status"], packaged_warnings=run["warnings"])
    result["jar_sha256"] = sha(jar)
    report.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["original", "packaged"])
    parser.add_argument("source", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--runtime", default=Path.home()/".local/opt/omicsmatic/vardict/1.8.3", type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--report", type=Path)
    a = parser.parse_args()
    for name, (_, size, h) in FILES.items():
        verify(a.source/name, size, h)
    probe(a.runtime)
    if a.mode == "original":
        result = run_original(a.source.resolve(), a.work.resolve(), a.runtime.resolve())
        (a.work/"original.json").write_text(json.dumps(result, indent=2) + "\n")
    elif a.jar and a.report:
        check_packaged(a.source.resolve(), a.work.resolve(), a.runtime.resolve(), a.jar.resolve(), a.report)
    else:
        parser.error("The packaged comparison requires --jar and --report.")
