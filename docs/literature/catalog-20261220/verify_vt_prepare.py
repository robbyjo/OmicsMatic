# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the Linux vt-prepare command against the independent P247 workflow.

Use Python 3.11+ without optimization. Supply trusted, installed executables
and a packaged JAR. By default this tests synthetic human chromosome 22
records. For a separate small, public control supply both --reference (plain
FASTA) and --input (VCF or BGZF VCF). The hprc option selects the workflow
branch only. No study data, network access or runtime installation required.

The reference pipeline uses private, sequential stdin/stdout files to check
each exit and prevent a late success from hiding an earlier failed stage.
Its aligned and simple branches are run explicitly, without automatic retry.
"""
import argparse
from collections import Counter
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile


VCF = "prepared.vcf.gz"
INDEX = VCF + ".tbi"
SEQUENCE = "ACGT" * 10 + "AAAAAAAA" + "ACGT" * 20
# A block substitution, right-shifted deletion, multiallelic call, duplicate
# pair, and unequal-length substitution for the alignment option.
VARIANTS = [
    (9, "AC", "GT", "0|1"), (44, "AA", "A", "1|0"),
    (61, "A", "C,G", "1|2"), (89, "A", "G", "1|1"),
    (89, "A", "G", "1|1"), (101, "ACGT", "TCGAT", "0|1"),
]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def snapshot(folder):
    return {f.relative_to(folder).as_posix(): sha(f) for f in folder.rglob("*") if f.is_file()}


def write_vcf(path, rows):
    with path.open("x", encoding="ascii", newline="\n") as f:
        f.write(f"##fileformat=VCFv4.2\n##contig=<ID=chr22,length={len(SEQUENCE)}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\n")
        for pos, ref, alt, sample in rows:
            assert SEQUENCE[pos - 1:pos - 1 + len(ref)] == ref
            f.write(f"chr22\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{sample}\n")


def run(log, folder, command, *, source=None, dest=None, expect=0):
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "JAVA_TOOL_OPTIONS") if k in os.environ}
    env.update(HOME=str(folder), TMPDIR=str(folder), TMP=str(folder), TEMP=str(folder),
               LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    label = f"{Path(command[0]).name} {command[1]}"
    log.write(("\n--- " + label + " ---\n").encode())
    log.flush()
    with subprocess.Popen(command, cwd=folder, env=env, stdin=source or subprocess.DEVNULL,
                          stdout=dest or log, stderr=log, start_new_session=True) as proc:
        try:
            code = proc.wait(timeout=600)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            raise RuntimeError(f"{label} timed out") from None
    if code != expect:
        raise RuntimeError(f"{label} expected exit {expect}, observed {code}")


def reference_run(log, folder, paths, ref, calls, simple):
    # Follow tprodanov/locityper-bench at ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2.
    folder.mkdir()
    genome = folder / "ref.fa"
    source = folder / calls.name
    shutil.copyfile(ref, genome)
    shutil.copyfile(calls, source)
    vt, bcftools = paths["vt"], paths["bcftools"]
    commands = [
        [bcftools, "norm", "-m-any", "-f", genome, source],
        [vt, "decompose_blocksub", *([] if simple else ["-a"]), "-"],
        [vt, "normalize", "-r", genome, "-"],
        [bcftools, "sort", "-"],
    ]
    previous = None
    for i, command in enumerate(commands):
        current = folder / f"stage-{i}.vcf"
        with current.open("xb") as out:
            if previous is None:
                run(log, folder, command, dest=out)
            else:
                with previous.open("rb") as src:
                    run(log, folder, command, source=src, dest=out)
        previous = current
    result = folder / VCF
    with previous.open("rb") as src:
        run(log, folder, [vt, "uniq", "-o", result, "-"], source=src)
    run(log, folder, [paths["tabix"], "-p", "vcf", result])
    return result


def normalized(stream):
    # Preserve release metadata, contigs, tags, sample labels and all record
    # bytes. bcftools embeds invocation-specific paths and dates in these lines.
    for line in stream:
        if not line.startswith((b"##bcftools_normCommand=", b"##bcftools_sortCommand=")):
            yield line


def compare_vcf(direct, packaged, synthetic, empty):
    digest = hashlib.sha256()
    first_contig = None
    region_digest = hashlib.sha256()
    records = 0
    columns = 0
    sites = Counter()
    with gzip.open(direct, "rb") as ref, gzip.open(packaged, "rb") as test:
        for i, (left, right) in enumerate(zip_longest(normalized(ref), normalized(test)), 1):
            assert left == right, ("VCF mismatch at normalized line", i)
            digest.update(left)
            if left.startswith(b"#"):
                assert not records, "VCF metadata after a variant"
                if left.startswith(b"#CHROM\t"):
                    columns += 1
                continue
            assert columns == 1, "Expected one VCF sample header"
            records += 1
            row = left.rstrip(b"\r\n").split(b"\t")
            assert len(row) >= 8 and b"," not in row[4], "Expected split biallelic calls"
            if first_contig is None:
                first_contig = row[0].decode("utf8")
            if row[0].decode("utf8") == first_contig:
                region_digest.update(left)
            if synthetic:
                pos = int(row[1])
                ref_allele, alt = row[3].decode("ascii"), row[4].decode("ascii")
                assert row[0] == b"chr22" and len(row) == 10 and pos > 0
                assert ref_allele == SEQUENCE[pos - 1:pos - 1 + len(ref_allele)]
                sites[pos, ref_allele, alt] += 1
    assert columns == 1 and (records == 0) == empty, "Unexpected header or record count"
    if synthetic and not empty:
        # Check these independent truths before comparing the release-specific
        # representation of the final complex allele with the direct run.
        expected = Counter([(9, "A", "G"), (10, "C", "T"), (40, "TA", "T"),
                            (61, "A", "C"), (61, "A", "G"), (89, "A", "G")])
        assert Counter({k: v for k, v in sites.items() if k[0] < 98}) == expected, sites
        assert records > 6, "Complex allele disappeared"
    return records, digest.hexdigest(), first_contig, region_digest.hexdigest()


def check_index(log, folder, tabix, vcf, contig, expected_hash):
    assert (vcf.parent / INDEX).stat().st_size, "Missing tabix index"
    folder.mkdir()
    listing = folder / "contigs.txt"
    with listing.open("xb") as stream:
        run(log, folder, [tabix, "-l", vcf], dest=stream)
    indexed = listing.read_text(encoding="utf8").splitlines()
    if contig is None:
        assert not indexed, "Unexpected indexed contigs for empty VCF"
    else:
        assert contig in indexed and not contig.startswith("-"), "First contig unavailable"
        query = folder / "query.vcf"
        with query.open("xb") as stream:
            run(log, folder, [tabix, vcf, contig], dest=stream)
        assert sha(query) == expected_hash, "Indexed query differs from decompressed VCF"
    return sha(listing)


def suite(root, paths, log, vt_digest=None):
    supplied = "input" in paths
    inputs = root / "inputs"
    inputs.mkdir()
    ref = inputs / "ref.fa"
    calls = inputs / "calls.vcf"
    if supplied:
        shutil.copyfile(paths["reference"], ref)
        with paths["input"].open("rb") as src:
            if src.read(2) == b"\x1f\x8b":
                calls = inputs / "calls.vcf.gz"
        shutil.copyfile(paths["input"], calls)
    else:
        ref.write_text(">chr22\n" + SEQUENCE + "\n", encoding="ascii")
        write_vcf(calls, VARIANTS)
        write_vcf(inputs / "empty.vcf", [])
        bad = inputs / "wrong.fa"
        bad.write_text(">chr22\n" + SEQUENCE[:8] + "TG" + SEQUENCE[10:] + "\n", encoding="ascii")
    initial = snapshot(inputs)
    cases = {}

    def check(name, *, mode=None, genome=ref, source=calls, runtime=paths["vt"],
              call_set="hprc", code=0, empty=False):
        folder = root / name
        folder.mkdir()
        output = folder / "analysis"
        if code == 0:
            direct = reference_run(log, folder / "direct", paths, genome, source, mode == "simple" or name == "retry")
        args = [paths["java"], "-jar", paths["jar"], "vt-prepare", "--vt", runtime,
                "--bcftools", paths["bcftools"], "--tabix", paths["tabix"],
                "--reference", genome, "--input", source, "--call-set", call_set,
                "--out", output, "--no-log", "--no-config"]
        if mode:
            args.extend(["--mode", mode])
        if name in ("retry", "no_retry", "truncated"):
            args.extend(["--vt-sha256", sha(runtime)])
        elif vt_digest is not None:
            args.extend(["--vt-sha256", vt_digest])
        run(log, folder, args, expect=code)
        info = json.loads((output / "analysis-status.json").read_bytes())
        status = {0: "no_result" if empty else "completed", 3: "skipped", 2: "failed"}[code]
        assert info["exit_code"] == code and info["status"] == status, (name, "analysis status")
        warning = (output / "WARNINGS.md").read_bytes()
        assert warning.strip(), (name, "empty diagnostics")
        case = cases[name] = dict(exit_code=code, status=status)
        if code:
            assert (b"SKIP3" if code == 3 else b"FAIL2") in warning, (name, "missing warning")
            assert all(not (output / f).exists() for f in (VCF, INDEX)), (name, "partial result")
            return
        if empty:
            assert b"NO_RESULT" in warning, "Empty result without diagnostic"
        elif not supplied:
            assert b"DUPLICATES REMOVED" in warning and b"removed 1 " in warning
            case["duplicate_warning"] = True
        if name == "retry":
            assert b"ALIGNED DECOMPOSITION FAILED" in warning
            case["retry_warning"] = True
        assert (output / "vt.log").is_file(), "Missing workflow log"
        result = output / VCF
        n, digest, contig, expected = compare_vcf(direct, result, not supplied, empty)
        idx = check_index(log, folder / "direct-query", paths["tabix"], direct, contig, expected)
        got = check_index(log, folder / "packaged-query", paths["tabix"], result, contig, expected)
        assert idx == got, "Different indexed contig lists"
        case.update(direct_match=True, records=n, normalized_vcf_sha256=digest,
                    tabix_match=True, indexed_contigs_sha256=idx, query_sha256=expected)
        print(name, n, "records verified", flush=True)
        return folder, output, args

    folder, output, args = check("public" if supplied else "auto")
    if not supplied:
        check("simple", mode="simple")
        check("empty", source=inputs / "empty.vcf", empty=True)
        check("bad_reference", genome=bad, code=2)
        # Inject a controlled error in a private test shim. Leave upstream binaries intact.
        def fault(name, condition, code):
            script = root / name
            exe = str(paths["vt"])
            script.write_text(
                f"#!{sys.executable}\nimport os,sys\n"
                f"if {condition}: sys.exit({code})\n"
                f"os.execv({exe!r}, [{exe!r}, *sys.argv[1:]])\n", encoding="utf8")
            script.chmod(0o700)
            return script

        fail = fault("reject_alignment", 'sys.argv[1:3] == ["decompose_blocksub", "-a"]', 32)
        check("retry", runtime=fail)
        check("no_retry", runtime=fail, mode="aligned", code=2)
        truncated = fault("truncate", 'sys.argv[1] == "normalize"', 0)
        check("truncated", runtime=truncated, code=2)
        assert cases["simple"]["normalized_vcf_sha256"] == cases["retry"]["normalized_vcf_sha256"]
    check("missing_vt", runtime=root / "absent-vt", code=3)
    check("excluded_1kgp", call_set="1kgp", code=3)
    before = snapshot(output)
    run(log, folder, args, expect=2)
    assert snapshot(output) == before, "Existing output changed"
    cases["reused_output"] = dict(exit_code=2, status="refused", unchanged=True)
    assert snapshot(inputs) == initial, "Input directory changed or an index was created there"
    return cases


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable verification checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "vt", "bcftools", "tabix", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--vt-sha256", help="Independent SHA-256 for a locally approved vt 0.57721 build")
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--input", type=Path)
    args = parser.parse_args()
    if bool(args.reference) != bool(args.input):
        parser.error("Supply both --reference and --input for a public control.")
    if args.out.exists():
        parser.error("Choose a new JSON report path.")
    java = shutil.which(args.java)
    if not java:
        parser.error("Supply the Java executable.")
    paths = dict(java=Path(java).resolve(strict=True), verifier=Path(__file__).resolve(strict=True))
    for key in ("jar", "vt", "bcftools", "tabix", "reference", "input"):
        value = getattr(args, key)
        if value:
            paths[key] = value.resolve(strict=True)
    before = {k + "_sha256": sha(p) for k, p in paths.items()}
    default_sha = "efa6e81ef96352a1bca1e491d98bbbd8ad02c3d35ca523fa5acdb8c6c92585a5"
    if before["vt_sha256"] != (args.vt_sha256 or default_sha).lower():
        parser.error("Check vt release identity and the independent --vt-sha256 digest before running.")
    with tempfile.NamedTemporaryFile(prefix="vt-check-", suffix=".log", delete=False) as log:
        try:
            with tempfile.TemporaryDirectory(prefix="vt-prepare-") as tmp:
                cases = suite(Path(tmp).resolve(), paths, log, args.vt_sha256)
            assert before == {k + "_sha256": sha(p) for k, p in paths.items()}, "An input changed"
        except Exception:
            print("Verification failed. Private diagnostic log at", log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()
    report = dict(status="verified", scope="supplied control" if args.input else "synthetic chr22",
                  cases=cases, **before)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
