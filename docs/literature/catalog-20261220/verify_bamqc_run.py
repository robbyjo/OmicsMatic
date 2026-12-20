#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise a trusted local v1.0.0 build on deterministic artificial paired reads."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

COMMIT = "99e7fee4f9325f960c5df7d980d40149301f4ca3"
SOURCES = {
    "Makefile": "a44e0bb519d361a069342e3f97efa205d7726bda03497d75c7b6f91263382029",
    "README.md": "0117c81437c4d9bd2d7d23efc248182dd423787a0318d60a9db951707567e75f",
    "bamqc_summary.py": "73cfb7b6087ec187634616b4c46718739bf538867c60e66517a10faada4471e3",
    "src/CommandLineParser.hpp": "02608c433a8539a7292f138108318d258a34504931e0bcc09d6ba0fa411fad42",
    "src/OverallNumbers.hpp": "b1628590cebbdb073588cc2c7322f9903125ed3ed97ec6ece282de792688396a",
    "src/QualityCheck.hpp": "dd380529e1b5684fc059039ac9a3a6a5eb08b19aee532ff55196e70240da72d7",
    "src/ReadQualityHasher.hpp": "4e0943151605d9533dd5433568f20cfd75b4c0130bfc95864dade73ace0a157f",
    "src/TripletCounting.hpp": "22d48f7c1f44033267f0b574a1e8eb3aa9045700a47952a8e5e31fb4a4a0bea8",
    "src/bamqualcheck.cpp": "a7350eedf924e171bd21d23d46e89294c1dd3a3cff9dc395742bf39b9fb520c9",
    "src/kmerstream/Kmer.cpp": "ce64936e5f0a715ddae73beb79419f1fe191e7a03b14b365ea2a4302c3287867",
    "src/kmerstream/Kmer.hpp": "220daf1443ceb12c22ffed87e9d1335ff93ea7713c8e15ee4b84db9b262b4944",
    "src/kmerstream/KmerIterator.cpp": "a9e84c11481a6bbfd65acec4e581437ea361039da660c9f3a243960ce84fbdd6",
    "src/kmerstream/KmerIterator.hpp": "bef689559f6d4eb828b0b27e8d774dd5405b973262d58d65d0eb0952fed39bdf",
    "src/kmerstream/RepHash.cpp": "ac63309cfccbd591e786163f96d8c32c183833275cdb51761ebc81142cb4fea7",
    "src/kmerstream/RepHash.hpp": "8e19551715a7254b9fc2de9a3fda101a6a488d2f5f4edabae9adcabba7e04b7c",
    "src/kmerstream/StreamCounter.hpp": "44e5f19709dab6e7e13671909e7fe6b34625cf81b8af11a352695c9833cacf94",
    "src/kmerstream/hash.cpp": "53e2eff2fcfb2eff98a482a356b6732e7f4f575ace7c14fe3d82e897d9d4fe54",
    "src/kmerstream/hash.hpp": "ed9e721933784f6a6a82e750bb2ee1199b63859c8ee5e043c3bb54f952b48157",
    "src/kmerstream/lsb.cpp": "1484387348359329b463921ec5cb33a7fa2c5da6f321c336a3082af29b2b22cc",
    "src/kmerstream/lsb.hpp": "ede12fbda6350bd4f7d7818bfdd72ed43b37ed5b7c51e8cc686fe136f36d1997",
    "src/kmerstream/mersennetwister.h": "7648abdc00002df6fce6d0d6479490e72061f14f8940e087975760a6235afe17",
    "src/version.h": "a00950fece445d1314cf3fa1800b6e347dd8c6ec676d8316c12e58ba89a7fb57"
}


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fixture(path):
    import random
    rng = random.Random(48419)
    ref = ''.join(rng.choices("ACGT", weights=[29,21,21,29], k=60000))
    fasta = path / "reference.fa"
    fasta.write_text(">chr1\n" + ''.join(ref[i:i+60]+'\n' for i in range(0,len(ref),60)))
    reads = []
    for lane, count in [('laneB', 2000), ('laneA', 3000)]:
        for i in range(count):
            left = rng.randrange(1,len(ref)-510)
            size = rng.randrange(335,500)
            right = left + size - 151
            other = 1024 if i%53 == 0 else 512 if i%71 == 0 else 0
            for first, start, mate in [(True,left,right),(False,right,left)]:
                seq = ref[start:start+151]
                q = rng.randrange(27,41) if lane == 'laneA' else rng.randrange(19,33)
                x = rng.randrange(1,150)
                base = rng.choice('ACGT'.replace(seq[x],''))
                seq = seq[:x]+base+seq[x+1:]
                flag = (99 if first else 147) | other
                row = [f"{lane}-{i}",flag,"chr1",start+1,60,"151M","=",mate+1,size if first else -size,
                       seq,chr(q+33)*151,"AS:i:146","NM:i:1",f"RG:Z:{lane}"]
                reads.append((start,'\t'.join(map(str,row))+'\n'))
    sam = path/'reads.sam'
    bam = path/'reads.bam'
    with sam.open('w') as handle:
        handle.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:60000\n")
        for lane in ('laneB','laneA'):
            handle.write(f"@RG\tID:{lane}\tSM:synthetic\tPL:ILLUMINA\n")
        for _, line in sorted(reads):
            handle.write(line)
    subprocess.run(['samtools','view','--no-PG','-b','-o',bam,sam],check=True)
    return bam, fasta


def summaries(path):
    with path.open() as f:
        header, *body = [[item.strip() for item in row] for row in csv.reader(f, delimiter="\t")]
    assert len(header) == len(set(header)) == 57 and len(body) == 2
    assert all(len(row) == len(header) for row in body)
    for row in body:
        # Flags come from Python sets, whose iteration order varies across processes.
        row[2:5] = [''.join(sorted(v)) for v in row[2:5]]
    return [header] + body


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    if not __debug__:
        raise SystemExit("Disable Python optimization to run verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--upstream", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    src = args.upstream.resolve(strict=True)
    java = Path(shutil.which(args.java)).resolve()
    jar = args.jar.resolve(strict=True)
    exe, script = src/"bamqualcheck", src/"bamqc_summary.py"
    inputs = dict(jar=jar, java=java, verifier=Path(__file__), binary=exe, python=Path(sys.executable),
                  samtools=Path(shutil.which("samtools")))
    before = {k+"_sha256": sha(p) for k,p in inputs.items()}
    assert SOURCES == {k: sha(src/k) for k in SOURCES}
    with tempfile.TemporaryDirectory(prefix="lane comparison ") as tmp:
        root = Path(tmp)
        bam, fasta = fixture(root)
        originals = {p.name: sha(p) for p in (bam,fasta)}
        report, summary = root/"direct.bamqc", root/"direct.tsv"
        subprocess.run([exe,"-r",fasta,"-c","chr1","-s","1","-i","1000","-o",report,bam],
                       check=True, cwd=root, timeout=120)
        with summary.open("wb") as handle:
            subprocess.run([sys.executable,"-I","-B",script,"-t",report], check=True,
                           cwd=root, stdout=handle, timeout=120)
        statuses = {}

        def run(name, mode, code, options):
            dest = root/name
            r = subprocess.run([java,"-jar",jar,"bamqc",mode,"--input",bam,"--chromosomes","chr1",
                                "--out",dest,*options,"--no-config","--no-log"], cwd=root,
                               capture_output=True, timeout=180, text=True)
            assert r.returncode == code, (name, r.stderr[-1500:])
            status = json.loads((dest/"analysis-status.json").read_bytes())
            assert status == {"status": {0:"completed", 2:"failed", 3:"skipped"}[code], "exit_code":code}
            statuses[name] = status
            warnings = (dest/"WARNINGS.md").read_text()
            manifest = (dest/"manifest.yaml").read_text()
            if code:
                marker = "SKIP3" if code == 3 else "FAIL2"
                assert marker in warnings and marker in r.stderr
                assert {p.name for p in dest.iterdir()} == {"WARNINGS.md","analysis-status.json","manifest.yaml"}
            else:
                assert ("EXCLUDE" if mode=="run" else "COUNTS ONLY") in warnings
                for p in dest.iterdir():
                    if p.name != "manifest.yaml":
                        assert sha(p) in manifest
            return dest

        opts = ["--reference",fasta,"--bamqualcheck",exe,"--summary-script",script,"--python",sys.executable]
        native = run("native","counts",0,[])
        full = run("full","run",0,opts)
        assert sha(report) == sha(full/"report.bamqc")
        assert summaries(summary) == summaries(full/"summary.tsv")
        assert sha(native/"counts.tsv") == sha(full/"counts.tsv")
        raw = report.read_text().splitlines()
        starts = [i for i,r in enumerate(raw) if r.startswith("sample_id ")]
        counters = [dict(row.split(" ") for row in raw[i:i+15]) for i in starts]
        assert rows(native/"counts.tsv") == counters
        assert [int(row["total_read_pairs"]) for row in counters] == [3000,2000]
        lanes = rows(full/"lanes.tsv")
        assert [(r["sample_id"],r["lane"],r["status"],r["flags"]) for r in lanes] == [
            ("synthetic","laneA","EXCLUDE","C"),("synthetic","laneB","EXCLUDE","CQ")]
        metrics = rows(full/"metrics.tsv")
        assert len(metrics)==84
        assert [(r["lane"],r["metric"]) for r in metrics if r["result"]=="FLAG"] == [
            ("laneA","TOTAL_BPS"), ("laneB","TOTAL_BPS"), ("laneB","MEAN_BASE_QUAL_PER_READ"),
            ("laneB","MEAN_BASE_QUAL_PER_POSITION")]
        for decision, original in zip(lanes, summaries(summary)[1:]):
            assert [''.join(sorted(decision[key])) for key in
                    ("failure_flags","joint_calling_flags","strict_flags")] == original[2:5]
        run("absent","run",3,opts[:2])
        run("failed_binary","run",2,[*opts[:3],"/bin/false",*opts[4:]])
        run("missing_dependency","run",3,[*opts[:-1],"/bin/false"])
        run("empty_report","run",2,[*opts[:3],"/bin/true",*opts[4:]])
        wrong = root/"short.fa"
        wrong.write_text(">chr1\nACGT\n")
        run("wrong_reference","run",2,["--reference",wrong,*opts[2:]])
        assert originals == {p.name: sha(p) for p in (bam,fasta)}
        checks = dict(status="verified",commit=COMMIT,verified_source_files=len(SOURCES),cases=statuses,
                      fixture=originals,pairs=5000,lanes=2,matched_counters=26,matched_fields=114,
                      tested_metrics=84,flag_comparison="unordered within each original set",
                      report_sha256=sha(report),counts_sha256=sha(native/"counts.tsv"),
                      summary_normalized_sha256=hashlib.sha256(json.dumps(summaries(summary)).encode()).hexdigest(),
                      metrics_sha256=sha(full/"metrics.tsv"),**before)
    assert before == {k+"_sha256": sha(p) for k,p in inputs.items()}
    assert SOURCES == {k: sha(src/k) for k in SOURCES}
    with args.out.open("x") as f:
        json.dump(checks,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
