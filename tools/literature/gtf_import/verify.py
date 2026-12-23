"""Verify native GTF import and the P032 exact gene-name join with independent and original controls."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

from studies import prepare

HERE = Path(__file__).resolve().parent
ATTRIBUTES = ("gene_id","gene_name","transcript_id","tag","level")
FIXED = "seqnames start end width strand source type score phase".split()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)


def equal(left, right):
    assert sha(left) == sha(right), (left,right)


def invoke(opt, name, method, *args, code=0):
    d = opt.out/name
    cmd = [opt.java, "-Xmx1g", "-jar", opt.jar, "rtracklayer", "--method", method, *args,
           "--out", d, "--no-config", "--no-log"]
    p = subprocess.run(cmd, timeout=900, capture_output=True)
    assert p.returncode == code, (name,p.returncode,p.stderr[-500:])
    assert json.loads((d/"analysis-status.json").read_text())["exit_code"] == code
    if code:
        token = "SKIP3" if code == 3 else "FAIL2"
        assert token in (d/"WARNINGS.md").read_text(encoding="utf-8") and token.encode() in p.stderr
        assert not list(d.glob("*.tsv"))
    return d


def all_intervals(gtf, table, count):
    # Separate parser for this pinned GENCODE grammar. Compare in order without loading the table.
    attr = re.compile(r'(?:^|; )([A-Za-z_0-9]+) (?:"([^"]*)"|([0-9]+))')
    n = 0
    with gzip.open(gtf, "rt", encoding="utf-8") as raw, table.open(encoding="utf-8") as stream:
        assert stream.readline().rstrip("\n").split("\t") == FIXED + list(ATTRIBUTES)
        for text in raw:
            if text.startswith("#"):
                continue
            chrom, source, kind, start, end, score, strand, phase, info = text.rstrip("\n").split("\t")
            attrs = {k: q or b for k,q,b in attr.findall(info)}
            assert score == "." and strand in ("+","-") and source != "."
            expected = [chrom,start,end,str(int(end)-int(start)+1),strand,source,kind,"NA",
                        "NA" if phase == "." else phase] + [attrs.get(k,"NA") for k in ATTRIBUTES]
            n += 1
            assert stream.readline() == "\t".join(expected)+"\n", n
        assert not stream.readline() and n == count
    return n


def original(opt, facts, full):
    current = opt.original/"1.72.0"
    probe = current/"probe.gtf"
    ranges = invoke(opt,"sample","gtf-ranges","--gtf",probe,"--attributes",",".join(ATTRIBUTES))
    joined = invoke(opt,"probe","gtf","--gtf",probe,"--results",current/"keys.tsv")
    equal(joined/"annotated.tsv",current/"probe-joined.tsv")
    audit = list(rows(joined/"join-audit.tsv"))
    assert [r["status"] for r in audit] == [
        "matched","matched","unmatched","missing_name","matched","matched","unmatched","unmatched","matched"]
    assert [r["input_row"] for r in audit] == list("112344567")
    assert sum(1 for _ in rows(ranges/"ranges.tsv")) == 517
    original_runs = {}
    for version in ("1.62.0", "1.72.0"):
        base = opt.original/version
        run, = rows(base/"versions.tsv")
        assert run["rtracklayer"] == version
        assert int(run["records"]) == facts["records"] and int(run["pairs"]) == facts["unique_pairs"]
        equal(full/"genes.tsv",base/"genes.tsv")
        equal(joined/"genes.tsv",base/"probe-genes.tsv")
        equal(ranges/"ranges.tsv",base/"ranges.tsv")
        equal(probe,base/"probe.gtf")
        assert {r["type"]:int(r["records"]) for r in rows(base/"types.tsv")} == facts["feature_counts"]
        original_runs[version] = run
    assert original_runs["1.72.0"]["dplyr"] == "1.2.1"
    for i,(actual,target) in enumerate(zip(rows(full/"annotated.tsv"),rows(current/"joined.tsv"),strict=True),1):
        assert [actual["gene_id"],str(i),actual["gene_name"]] == list(target.values()), i
    assert i == facts["genes"]
    return original_runs


def negative_controls(opt):
    bad = opt.out/"invalid.gtf"
    bad.write_bytes((opt.original/"1.72.0/probe.gtf").read_bytes() + b"bad\tlast\trow\n")
    ragged = opt.out/"ragged.tsv"
    ragged.write_bytes(b"gene_id\tq\nG.1\t2\nG.1\n")
    small = opt.original/"1.72.0/probe.gtf"
    bad_cases = {}
    for name,method,source,extra,rc in (
            ("missing","gtf",opt.out/"absent.gtf",[],3),
            ("no-results","gtf",small,["--results",opt.out/"absent.tsv"],3),
            ("ragged","gtf",small,["--results",ragged],2),
            ("malformed","gtf-ranges",bad,[],2),
            ("reserved","gtf-ranges",small,["--attributes","gene_id,start"],2),
            ("invalid-method-argument","gtf",small,["--attributes","gene_id"],2)):
        invoke(opt,name,method,"--gtf",source,*extra,code=rc)
        bad_cases[name] = rc
    return bad_cases


def main(opt):
    opt.out.mkdir()
    inputs = opt.out/"prepared"
    inputs.mkdir()
    facts = prepare(opt.gtf,opt.counts,opt.scripts,inputs)
    assert (facts["records"],facts["unique_pairs"],facts["matched"],facts["samples"]) == (1968859,61852,61852,96)
    assert facts["duplicate_names"] == 122 and facts["unmatched"] == facts["ambiguous_ids"] == 0
    full = invoke(opt,"full","gtf","--gtf",opt.gtf,"--results",inputs/"results.tsv")
    equal(full/"genes.tsv",inputs/"expected-genes.tsv")
    equal(full/"annotated.tsv",inputs/"expected-annotated.tsv")
    assert {r["type"]:int(r["records"]) for r in rows(full/"types.tsv")} == facts["feature_counts"]
    for i,row in enumerate(rows(full/"join-audit.tsv"),1):
        assert row["status"] == "matched" and row["matches"] == "1"
        assert row["output_row"] == row["input_row"] == str(i)
    assert i == facts["genes"]
    versions = original(opt,facts,full)
    negatives = negative_controls(opt)
    print("Checked IDs, annotated counts, two R references, recovery and probe intervals",flush=True)
    entire = invoke(opt,"entire","gtf-ranges","--gtf",opt.gtf,"--attributes",",".join(ATTRIBUTES))
    equal(full/"types.tsv",entire/"types.tsv")
    intervals = all_intervals(opt.gtf,entire/"ranges.tsv",facts["records"])
    report = dict(jar_sha256=sha(opt.jar),studies=facts,original=versions,intervals=intervals,
                  reference_sha256=sha(HERE/"reference.R"),verifier_sha256=sha(Path(__file__)),
                  studies_sha256=sha(HERE/"studies.py"),recovery=negatives,probe_features=517,
                  ranges_sha256=sha(entire/"ranges.tsv"),counts_comparison_cells=facts["genes"]*facts["samples"],
                  results_reproduced=False)
    with (opt.out/"checked.json").open("x",encoding="utf-8",newline="\n") as f:
        json.dump(report,f,ensure_ascii=False,indent=2)
        f.write("\n")
    print("Verified all intervals and full gene map")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions when running this check")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    for key in ("gtf","counts","scripts","jar","original","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    main(parser.parse_args())
