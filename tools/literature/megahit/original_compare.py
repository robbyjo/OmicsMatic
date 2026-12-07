"""Check each empirical assembly, its actual upstream finalizer and its alignment to both references."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fasta(path):
    records = {}
    name = None
    pieces = []
    with path.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if name is not None:
                    records[name] = b"".join(pieces)
                name = line[1:].split()[0].decode()
                assert name not in records, name
                pieces = []
            else:
                assert name is not None
                pieces.append(line.strip())
    if name is not None:
        records[name] = b"".join(pieces)
    return records


def metrics(records):
    lengths = sorted(map(len, records.values()), reverse=True)
    total = sum(lengths)
    seen = 0
    for length in lengths:
        seen += length
        if seen * 2 >= total:
            return dict(contigs=len(lengths), bases=total, min_bp=lengths[-1], max_bp=lengths[0], N50_bp=length)
    raise ValueError("The empirical assembly is empty")


def sequence_keys(records):
    table = bytes.maketrans(b"ACGTN", b"TGCAN")
    return Counter(min(seq, seq.translate(table)[::-1]) for seq in records.values())


def union_bp(intervals):
    total = end = 0
    for lo, hi in sorted(intervals):
        total += max(hi - max(end, lo), 0)
        end = max(end, hi)
    return total


def align(args, out, reference, assembled, queries):
    prefix = out / "alignment"
    with (out / "align.log").open("wb") as log:
        subprocess.run([args.mummer / "nucmer", "--maxmatch", "-p", prefix, reference, assembled],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    best = out / "one-to-one.delta"
    with best.open("wb") as stream:
        subprocess.run([args.mummer / "delta-filter", "-1", prefix.with_suffix(".delta")], stdout=stream, check=True)
    coords = out / "coords.tsv"
    with coords.open("wb") as stream:
        subprocess.run([args.mummer / "show-coords", "-THrcl", best], stdout=stream, check=True)
    refs = fasta(reference)
    ref_intervals, query_intervals = defaultdict(list), defaultdict(list)
    bases, weighted, rows = 0, 0, 0
    for line in coords.read_text().splitlines():
        fields = line.split("\t")
        r, q = fields[-2:]
        r1, r2, q1, q2, rlen = map(int, fields[:5])
        assert r in refs and q in queries
        assert int(fields[7]) == len(refs[r]) and int(fields[8]) == len(queries[q])
        ref_intervals[r].append((min(r1,r2)-1, max(r1,r2)))
        query_intervals[q].append((min(q1,q2)-1, max(q1,q2)))
        bases += rlen
        weighted += rlen * float(fields[6])
        rows += 1
    assert rows > 0
    genomes = {}
    for strain in ("PCC7942", "PCC6803"):
        ids = [x for x in refs if x.split("|")[0] == strain]
        covered = sum(union_bp(ref_intervals[x]) for x in ids)
        size = sum(len(refs[x]) for x in ids)
        assert 0 < covered <= size
        genomes[strain] = dict(replicons=len(ids), reference_bp=size, aligned_reference_bp=covered,
                               fraction_covered=covered/size)
    return dict(alignment_blocks=rows, aligned_contigs=len(query_intervals),
                aligned_query_bp=sum(map(union_bp, query_intervals.values())),
                total_query_bp=sum(map(len,queries.values())), references=genomes,
                reference_alignment_length_weighted_percent_identity=weighted/bases,
                one_to_one_coords_sha256=digest(coords))


def filter_original(exe, paths, out, report, min_length):
    with out.open("wb") as fa, report.open("wb") as stats:
        with subprocess.Popen([exe, "filterbylen", str(min_length)], stdin=subprocess.PIPE,
                              stdout=fa, stderr=stats) as proc:
            for f in paths:
                with f.open("rb") as source:
                    shutil.copyfileobj(source, proc.stdin)
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("Original finalizer failed")


def native(jar, release, route, out, flags):
    subprocess.run(["java", "-XX:ActiveProcessorCount=2", "-jar", jar, "megahit", route,
                    "--release", release, *flags, "--out", out], check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release", choices=("1.1.4", "1.2.9"), required=True)
    for key in ("direct", "packaged", "data", "runtime", "mummer", "jar", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--expected-jar-sha256", required=True)
    p.add_argument("--min-contig-len", type=int, default=200)
    a = p.parse_args()
    assert digest(a.jar) == a.expected_jar_sha256
    a.out.mkdir(parents=True, exist_ok=False)
    outputs = [x / "final.contigs.fa" for x in (a.direct, a.packaged)]
    direct, packaged = map(fasta, outputs)
    stats = metrics(direct)
    exact_final = digest(outputs[0]) == digest(outputs[1])
    left, right = sequence_keys(direct), sequence_keys(packaged)
    shared = left & right
    final_comparison = dict(identical_fasta_bytes=exact_final, exact_ordered_records=direct==packaged
                            and list(direct)==list(packaged), source_stats=stats, packaged_stats=metrics(packaged),
                            source_fasta_sha256=digest(outputs[0]), packaged_fasta_sha256=digest(outputs[1]),
                            shared_strand_independent_contigs=sum(shared.values()),
                            shared_strand_independent_bases=sum(len(s)*n for s,n in shared.items()),
                            all_strand_independent_contigs_exact=left==right)
    inputs = [x / "intermediate_contigs" for x in (a.direct, a.packaged)]
    k_values = sorted(int(m.group(1)) for f in inputs[0].iterdir()
                      if (m := re.fullmatch(r"k(\d+)\.contigs\.fa", f.name)))
    assert k_values
    checked = {}
    for label, folder, target in zip(("direct", "packaged"), inputs, outputs):
        parts = sorted(folder.glob("*.final.contigs.fa")) + [folder / f"k{k_values[-1]}.contigs.fa"]
        source_fa = a.out / (label + "-source.fa")
        source_stats = a.out / (label + "-source-stats.txt")
        filter_original(a.runtime / "bin/megahit_toolkit", parts, source_fa, source_stats, a.min_contig_len)
        dst = a.out / (label + "-java-finalize")
        native(a.jar, a.release, "finalize", dst, ["--intermediates", folder.resolve(), "--final-k",
                                                    str(k_values[-1]), "--min-contig-len", str(a.min_contig_len)])
        assert digest(target) == digest(source_fa) == digest(dst / "final.contigs.fa")
        assert source_stats.read_bytes() == (dst / "contig-stats.txt").read_bytes()
        checked[label] = dict(fasta_byte_exact=True, stats_byte_exact=True,
                              final_fasta_sha256=digest(target), original_contig_statistics=source_stats.read_text().strip(),
                              input_fragment_sha256={part.name:digest(part) for part in parts})
    source_data = json.loads((a.data / "inputs.json").read_bytes())
    reads = [a.data / ("mixed." + str(i) + ".fq") for i in (1, 2)]
    file_list = a.out / "reads.list"
    file_list.write_text("".join(str(f.resolve())+"\n" for f in reads))
    expected = a.out / "source-read-stat.txt"
    with expected.open("wb") as output:
        with subprocess.Popen([a.runtime / "bin/megahit_toolkit", "readstat"], stdin=subprocess.PIPE,
                              stdout=output) as proc:
            for f in reads:
                with f.open("rb") as source:
                    shutil.copyfileobj(source, proc.stdin)
            proc.stdin.close()
            assert proc.wait() == 0
    dest = a.out / "java-read-stat"
    native(a.jar, a.release, "read-stat", dest, ["--inputs", file_list.resolve()])
    assert expected.read_bytes() == (dest / "read-stat.txt").read_bytes()
    result = dict(status="PASS" if left==right else "ASSEMBLY_DIFFERENCE", release=a.release,
                  minimum_contig_length=a.min_contig_len,
                  jar_sha256=a.expected_jar_sha256, inputs=source_data, k_values=k_values,
                  direct_vs_packaged=final_comparison, original_vs_native_finalize=checked,
                  read_stat={"byte_identical":True,"source_output":expected.read_text().splitlines()},
                  reference_alignment=align(a,a.out,a.data/"reference.fa",outputs[0],direct))
    (a.out / "comparison.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
