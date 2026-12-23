# SPDX-License-Identifier: GPL-3.0-or-later
"""Check how genotype errors and a partial match affect the two original reports."""
import argparse
from pathlib import Path
import csv
import subprocess
import hashlib
import json

def read_rows(p):
    with p.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def challenge(panel,dest):
    """Imperfect technical replicate, partial overlap and two exact replicates."""
    dest.mkdir()
    order=read_rows(panel/"roster.tsv")
    assert len(order)==28 and all(r['FID']==f'F{i:03d}' for i,r in enumerate(order,1))
    (dest/'cohort.bim').write_bytes((panel/'cohort.bim').read_bytes())
    bed=bytearray((panel/"cohort.bed").read_bytes())
    assert len(bed)==3+53960*7
    def read(i):
        return (bed[at+i//4] >> (2*(i%4))) & 3
    def put(i,v):
        shift=2*(i%4)
        bed[at+i//4]=(bed[at+i//4] & ~(3<<shift)) | v<<shift
    # Replace the fourth replicate with a record sharing only part of the second record's calls.
    # Swap in a distinct background by taking the second half from F027 and removing its source.
    for n in range(53960):
        at=3+n*7
        assert read(21)==read(0) and read(1)==read(25)
        if n%101==0:
            put(21,1)
        elif n%43==0:
            put(21,{0:2,2:0,3:0}[read(0)])
        if n>=26980:
            put(25,read(26))
    # Omit F027 and F028 to avoid a second artificial match. Clear the padding bits.
    for n in range(53960):
        at=3+n*7
        put(26,0)
        put(27,0)
    for name,k in [("cohort.fam",26),("roster.tsv",27)]:
        (dest/name).write_bytes(b"".join((panel/name).read_bytes().splitlines(keepends=True)[:k]))
    (dest/"cohort.bed").write_bytes(bed)

def check(panel, dest, java, jar, king):
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    from verify import KING
    assert sha(king) == KING
    recorded = json.loads((panel.parent / "checked.json").read_text())["panel"]["outputs"]
    assert all(sha(panel / k) == v for k, v in recorded.items())
    challenge(panel, dest)
    checked = {}
    known = {("F001","F022"), ("F005","F018"), ("F008","F013")}
    partial = ("F002","F026")
    for kind, flags in [("con", ["--duplicate"]), ("seg", ["--ibdseg","--degree","2"])]:
        subprocess.run([king, "-b","cohort.bed",*flags,"--prefix","raw"], cwd=dest,
                       capture_output=True, check=True, timeout=180)
        raw = dest / ("raw." + kind)
        report = read_rows(raw)
        matches = {tuple(sorted([r["FID1"],r["FID2"]])): r for r in report}
        assert len(matches) == len(report) == 3
        if kind == "con":
            assert matches.keys() == known
            pair = matches[("F001","F022")]
            assert [int(pair[k]) for k in ("N","N_IBS0","N_IBS1","N_IBS2")] == [53425,732,510,52183]
            assert [float(pair[k]) for k in ("Concord","HomConc","HetConc")] == [0.97675,0.97980,0.97034]
            missing = {"F001","F005","F013"}
        else:
            assert matches.keys() == (known - {("F001","F022")}) | {partial}
            assert matches[partial]["InfType"] == "FS"
            assert float(matches[partial]["IBD2Seg"]) == 0.4957
            missing = {"F005","F013"}
        review = dest / (kind+".tsv")
        with review.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            ids = ["FID1","ID1","FID2","ID2"]
            writer.writerow([*ids, "DECISION"])
            for pair,r in matches.items():
                writer.writerow([*(r[k] for k in ids), "distinct" if pair == partial else "same-person"])
        target = dest / kind
        subprocess.run([java,"-jar",jar,"study-stats","king-cohorts","--source","king227",
                        "--king",king,"--input",dest/"cohort.bed","--roster",dest/"roster.tsv",
                        "--prefer-group","B","--review",review,"--report",kind,"--out",target,
                        "--no-log","--no-config"],cwd=dest,check=True,timeout=180)
        assert raw.read_bytes() == (target/("original."+kind)).read_bytes()
        assert {r["FID"] for r in read_rows(target/"remove.tsv")} == missing
        kept = [r["FID"] for r in read_rows(target/"keep.tsv")]
        assert set(partial).issubset(kept) and len(kept) == 26-len(missing)
        checked[kind] = dict(rows=len(report),kept=len(kept),removed=len(missing),source_sha256=sha(raw))
    result = dict(reports=checked,verifier_sha256=sha(Path(__file__)),jar_sha256=sha(jar),
                  bed_sha256=sha(dest/"cohort.bed"),observed_concordance=0.97675,
                  partial_match_report="FS",partial_match_IBD2=0.4957,actual_pedigree_inferred=False)
    (dest/"checked.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["panel","dest","java","jar","king"]:
        parser.add_argument("--"+option, required=True, type=lambda p: Path(p).resolve())
    check(**vars(parser.parse_args()))
