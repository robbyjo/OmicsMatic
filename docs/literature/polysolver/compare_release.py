# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the author's two numerical passes privately. No distribution or genomes included."""
from pathlib import Path
import csv
import hashlib
import io
import math
import os
import re
import subprocess
import tarfile
import zipfile

ARCHIVE = "https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.3344/MediaObjects/41587_2015_BFnbt3344_MOESM7_ESM.zip"
ZIP_HASH = "627759e03ea38ed7dbcfdb5587ce79a8b7139acf3ec6e014b63e8c8b0aefac8a"
FIRST = "first_allele_calculations.pl"
SECOND = "second_allele_calculations.pl"
FILTER = "filter_hla_mutect.pl"
SPLIT = "remove_synonymous_hla_mutect.pl"
COMMON = "common_functions_typing.pl"
FREQ = "data/HLA_FREQ.txt"
RAW = "test/orig.call_stats.hla_b_39_01_01_02l.out"
ANNOTATED = "test/orig.indiv.mutect.filtered.nonsyn.annotated"
WINNERS = "test/orig.winners.hla.txt"
ALLELES = ("hla_a_01_01_01_01", "hla_a_02_01_01", "hla_a_24_02", "hla_a_99_99",
           "hla_b_39_01_01_02l", "hla_b_07_02", "hla_c_07_01_05", "hla_c_06_02_01_01")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(path, value):
    with path.open("x", encoding="ascii", newline="") as f:
        f.write(value)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def prepare(original, root):
    """Extract only pinned statistics, test tables and code to a private temporary folder."""
    require(sha(original) == ZIP_HASH, "Check the publisher software ZIP")
    scripts = {"scripts/" + n for n in (COMMON, FIRST, SECOND, FILTER, SPLIT)}
    needed = scripts | {FREQ, RAW, ANNOTATED, WINNERS}
    with zipfile.ZipFile(original) as z:
        with tarfile.open(fileobj=io.BytesIO(z.read("nbt.3344-S3.gz")), mode="r:gz") as t:
            data = {k: t.extractfile("polysolver/" + k).read() for k in needed}
    for k in needed - scripts:
        dest = root / k
        dest.parent.mkdir(exist_ok=True)
        dest.write_bytes(data[k])
    (root / "scripts").mkdir()

    def source(k):
        return data["scripts/" + k].decode("utf-8").replace("\r", "")

    # Only these numeric functions are needed. Avoid importing the alignment library.
    lib = source(COMMON)
    parts = []
    for name in ("get_score_hash_log", "get_likelihood_log", "get_err_hash_illumina",
                 "md_to_match_string", "get_hla_frequencies", "process_insert_size",
                 "population_prior_likelihood_component"):
        start = lib.index("sub " + name + " ")
        parts.append(lib[start:lib.index("\nsub ", start)])
    write(root / "scripts" / COMMON, "use strict;\n" + "\n".join(parts) + "\n1;\n")
    for name in (FIRST, SECOND, FILTER, SPLIT):
        text = source(name)
        if name in (FIRST, SECOND):
            text = re.sub(r"(?m)^use (?:Bio::DB::Sam|List::MoreUtils)\b.*\n", "", text)
        if name == FIRST:
            # Feed exactly the ordered SAM fields at the output boundary of samtools view.
            mark = "@lines = " + chr(96) + "$SAMTOOLS view $bam" + chr(96) + ";"
            require(text.count(mark) == 1, "Unrecognized first pass")
            text = text.replace(mark, 'open my $tab, "<", $bam or die; @lines = <$tab>; close $tab;')
        if name == FILTER:
            text = text.replace("use List::MoreUtils qw/ uniq /;", "use List::Util qw/ uniq /;")
        write(root / name, text)
    return {k: hashlib.sha256(v).hexdigest() for k, v in data.items()}


def perl(root, binary, *args):
    env = dict(os.environ, LC_ALL="C", LANG="C")
    if Path(binary).is_absolute():
        env["PATH"] = str(Path(binary).parent) + os.pathsep + env.get("PATH", "")
    p = subprocess.run([binary, *args], cwd=root, env=env, capture_output=True, timeout=90)
    require(p.returncode == 0 and not p.stderr, "Check Perl and POSIX tools for " + args[0])


def controls(root):
    # Artificial match indicators and quality values. Sequence fields are placeholders.
    sam = ["@HD\tVN:1.6\tSO:unsorted\n"] + [f"@SQ\tSN:{a}\tLN:3000\n" for a in ALLELES]
    for k, allele in enumerate(ALLELES):
        lines = []
        for i in range((13, 10, 7, 22, 10, 10, 11, 10)[k]):
            name = ("shared" if i < 7 else f"unique{k}-") + str(i)
            for side in range(2):
                size = [-1, 1][side] * (111 + i % 4)
                q = "".join(chr(33 + ((i * 13 + side * 5 + j + k) % 94)) for j in range(12))
                md = ["12", "2C9", "0C11", "1A0C9", "11A0"][(i + side + k) % 5]
                flag = (99, 147)[side]
                start, mate = (1, 101) if not side else (101, 1)
                lines.append(f"{name}\t{flag}\t{allele}\t{start}\t50\t12M\t=\t{mate}\t{-size}\t"
                             f"NNNNNNNNNNNN\t{q}\tAS:i:1\tMD:Z:{md}\n")
        write(root / (allele + ".sam"), "".join(lines))
        sam.extend(lines)
    write(root / "controls.sam", "".join(sam))
    write(root / "ids", "\n".join(ALLELES) + "\n")
    write(root / "hist", "insert_size\tcount\n111\t2\n112\t7\n113\t1\n")


def original_scores(root, binary, population, inserts):
    target = population + inserts
    (root / target).mkdir()
    first = []
    for allele in ALLELES:
        perl(root, binary, FIRST, allele + ".sam", ".", "unused", inserts, population, allele, "1", target)
        line = (root / target / (allele + ".lik1")).read_text().splitlines()[-1]
        require(line.startswith("lik1\t"), "First likelihood")
        first.append(allele + "\t" + line.split("\t")[1] + "\n")
    counts = target + "/counts"
    write(root / counts, "".join(first))
    perl(root, binary, SECOND, population, counts, "ids", "1", ".", target)
    return {a: [float((root / target / (a + ".lik" + k)).read_text().splitlines()[-1].split("\t")[1])
                for k in ("1", "2")] for a in ALLELES}


def compare_scores(scores, dest):
    rows = read(dest / "scores.tsv")
    require(len(rows) == len(scores) and set(r["allele"] for r in rows) == scores.keys(), "Candidate set")
    largest = 0
    for r in rows:
        for key, want in zip(("first", "second"), scores[r["allele"]]):
            observed = float(r[key])
            require(math.isclose(observed, want, abs_tol=1e-10, rel_tol=2e-12), key + " score")
            largest = max(largest, abs(observed-want))
    expected = []
    for locus in "abc":
        group = sorted(k for k in scores if k.startswith("hla_" + locus + "_"))
        best = [max(group, key=lambda k: scores[k][j]) for j in (0, 1)]
        expected.append("\t".join(["HLA-" + locus.upper(), *best]))
    require((dest / "winners.hla.txt").read_text().splitlines() == expected, "Winner selection")
    return {"alleles": len(scores), "scores": len(scores) * 2, "max_absolute_error": largest}


def test_filters(root, binary, run):
    body = ["individual\tcontig\tposition\tjudgement\tt_ref_count\tt_alt_count\tn_ref_count\tn_alt_count\tprotein_change\n"]
    for i, (group, k, tumor, normal, judgement, label) in enumerate([
            ("tie", 0, 4, 0, "KEEP", "p.A1T"), ("tie", 1, 2, 0, "KEEP", "p.A1T"),
            ("tie", 2, 4, 0, "KEEP", "p.A1T"), ("tie", 4, 2, 0, "KEEP", "p.A4A"),
            ("excluded", 5, 2, 0, "KEEP", "p.A269A"), ("excluded", 6, 2, 0, "KEEP", "p.T214T"),
            ("excluded", 7, 2, 0, "KEEP", "p.T238T"), ("repeat", 0, 8, 0, "KEEP", "p.T4T"),
            ("repeat", 0, 3, 0, "KEEP", "p.T5T"), ("low", 2, 1, 0, "KEEP", "p.A1T"),
            ("background", 2, 5, 1, "KEEP", "p.A1T"), ("no", 5, 5, 0, "REJECT", "p.A1T"),
            ("skip", 4, 6, 0, "KEEP", "intron"), ("max", 0, 4, 0, "KEEP", "p.A2T"),
            ("max", 1, 6, 0, "KEEP", "p.A2T")], 1):
        body.append(f"{group}\t{ALLELES[k]}\t{i}\t{judgement}\t10\t{tumor}\t9\t{normal}\t{label}\n")
    write(root / "annotated.tsv", "".join(body))
    result = {}
    for key, input_name in [("controls", "annotated.tsv"), ("published", ANNOTATED)]:
        folder = "filter_" + key
        (root / folder).mkdir()
        perl(root, binary, FILTER, input_name, "indiv", folder, "0", ".")
        perl(root, binary, SPLIT, folder + "/indiv.mutect.filtered.annotated", "indiv", folder)
        if input_name == ANNOTATED:
            # The published annotate_hla_mutect.pl writes the status but omits its column name.
            run("filter", "--input", root / input_name, expected=2)
            lines = (root / input_name).read_text().splitlines()
            require(len(lines) == 2 and len(lines[0].split("\t")) == 55 and len(lines[1].split("\t")) == 56,
                    "Original annotated width")
            require(lines[1].split("\t")[-4] == "splice_site", "Unlabelled status")
            lines[0] = lines[0].replace("\texon_number\t", "\tstatus\texon_number\t")
            input_name = "status-header.tsv"
            write(root / input_name, "\n".join(lines) + "\n")
        dest = run("filter", "--input", root / input_name)
        result[key] = {}
        for field, suffix in [("filtered", "filtered"), ("ambiguous", "ambiguous"),
                              ("synonymous", "filtered.syn"), ("nonsynonymous", "filtered.nonsyn")]:
            want = (root / folder / ("indiv.mutect." + suffix + ".annotated")).read_text().splitlines()
            got = (dest / (field + ".tsv")).read_text().splitlines()
            if key == "published":
                want[0] = want[0].replace("\texon_number\t", "\tstatus\texon_number\t")
            require(got == want, key + " " + field)
            result[key][field] = len(got) - 1
    raw = run("filter", "--input", root / RAW)
    kept, annotated = read(raw / "filtered.tsv"), read(root / "status-header.tsv")
    require(len(kept) == len(annotated) == 1, "Raw and annotated subset")
    for field in ("contig", "position", "t_ref_count", "t_alt_count", "n_ref_count", "n_alt_count", "judgement"):
        require(kept[0][field] == annotated[0][field], "Raw count evidence " + field)
    result["published_missing_status_header_exit"] = 2
    result["raw_count_pass"] = len(kept)
    return result


def test_selection(root, run):
    # Preserve the original winner labels. Change only order and multiplicity as controls.
    original = root / WINNERS
    rows = [line.split("\t") for line in original.read_text().splitlines()]
    normal = root / "same.tsv"
    write(normal, "".join(f"{gene}\t{b}\t{a}\n" for gene, a, b in reversed(rows)))
    modified = root / "fewer.tsv"
    write(modified, "".join(f"{gene}\t{a}\t{a}\n" for gene, a, b in rows))
    for path, decision in [(normal, "CONCORDANT"), (modified, "MORE_HETEROZYGOUS")]:
        dest = run("select", "--pooled", original, "--normal", path)
        row = read(dest / "selection.tsv")[0]
        require(row["decision"] == decision, "Selection decision")
        require(int(row["pooled_het_full"]) == int(row["pooled_het_two_field"]) == 1, "Heterozygosity")
        if path == modified:
            require(row["candidate_source"] == "POOLED", "Direction")
            require((dest / "candidate.hla.txt").read_text() == original.read_text(), "Whole profile")
    return {"winner_loci": len(rows), "permutation": "CONCORDANT", "extra_locus": "POOLED"}
