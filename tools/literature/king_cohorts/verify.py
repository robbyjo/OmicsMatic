# SPDX-License-Identifier: GPL-3.0-or-later
"""Private reproduction of two KING screens, the P130 R extract and explicit decisions."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import zipfile

from panel import build, sha

ROOT = Path(__file__).resolve().parents[3]
EX = ROOT / "examples/king-cohorts"
DOC = ROOT / "docs/literature"
CONTROLS = DOC / "king-historical-development/controls.zip"
KING = "bb536db9d357af51d92c626c981f235f9a6b03f5bbf325ad070122b3d1b0b483"
RELEASE = "5995ae4b0997e04da92474023d2b42b63546351b1d8d889875e97e8219ad67d9"
SCRIPTS = "lincoln-shade-np_phewas-511a384/code/prep/rosmap/"
HEAD = "FID1\tID1\tFID2\tID2\tDECISION\n"


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ids(path):
    return [(r["FID"], r["IID"]) for r in table(path)]


def key(r):
    return frozenset(((r["FID1"], r["ID1"]), (r["FID2"], r["ID2"])))


def run(args):
    assert not os.sys.flags.optimize
    root = args.out.resolve()
    root.mkdir(parents=True)
    assert sha(args.king) == KING
    assert sha(args.archive) == RELEASE
    assert sha(CONTROLS) == "80cd2df5e6ffaf511e70771cc1b2246f2dde3d4bda8d5c906b0fbf59eb324f93"
    with zipfile.ZipFile(args.archive) as z:
        script = z.read(SCRIPTS + "10_rosmap_adc_related.R")
        shell = z.read(SCRIPTS + "05_remove_adc_dups.sh")
    r_hash = hashlib.sha256(script).hexdigest()
    sh_hash = hashlib.sha256(shell).hexdigest()
    assert r_hash == "e212044a59cb2d4b82dc9b0f468888b61d4084a2df5884f40fe7b9aa7f509850"
    assert sh_hash == "29be547b25c4f786e30ef017d530b313e8f8f8b4b890c5d79b37038929976468"
    versions = subprocess.check_output([args.rscript, "--vanilla", "-e",
        'cat(R.version.string,as.character(packageVersion("data.table")),as.character(packageVersion("magrittr")))'],
        cwd=root, text=True)
    jar = args.jar.resolve()
    successes, errors, projections, screens = {}, {}, {}, {}
    panel = root / "panel"
    population = build(args.data, panel)
    assert population["selected_variants"] == 53960 and population["overlaps"] == 4

    def execute(name, source, path, members, prefer, review=None, code=0, *extra):
        dest = root / name
        cmd = [args.java, "-jar", jar, "study-stats", "king-cohorts", "--source", source,
               "--input", path, "--roster", members, "--prefer-group", prefer, "--out", dest]
        if review:
            cmd += ["--review", review]
        proc = subprocess.run([*cmd, *extra, "--no-log", "--no-config"], cwd=root,
                              capture_output=True, timeout=240)
        assert proc.returncode == code, (name, proc.returncode, proc.stderr[-700:])
        status = json.loads((dest / "analysis-status.json").read_text())
        assert status["exit_code"] == code and (dest / "WARNINGS.md").stat().st_size > 0
        if code:
            errors[name] = code
            marker = b"SKIP3" if code == 3 else b"FAIL2"
            assert marker in proc.stderr and marker in (dest / "WARNINGS.md").read_bytes()
            assert not any(f.suffix in (".tsv",".txt",".seg",".con",".log") for f in dest.iterdir())
        else:
            assert status["status"] == "completed-with-warnings"
            rows = table(dest / "review.tsv")
            assert len(rows) == len(set(map(key,rows)))
            case = dict(reviewed=bool(review), rows=len(table(dest / "pairs.tsv")), pairs=len(rows))
            if review:
                keep, drop = ids(dest / "keep.tsv"), ids(dest / "remove.tsv")
                assert set(keep).isdisjoint(drop)
                assert sorted(keep + drop) == sorted(ids(members))
                assert keep == [p for p in ids(members) if p not in drop]
                assert ids(dest / "members.tsv") == ids(members)
                case.update(kept=len(keep), removed=len(drop))
            else:
                assert not (dest / "keep.tsv").exists() and not (dest / "remove.tsv").exists()
                assert all(v["DECISION"] == "pending" for v in rows)
            assert (dest / "second-ids.txt").exists() == (source == "kin0")
            successes[name] = case
        return dest

    def r_export(name, pairs, result, exact=True):
        # The unmodified script loads an unused phenotype file. This placeholder is not study data.
        folder = root / ("r-" + name)
        d = folder / "data/rosmap"
        d.mkdir(parents=True)
        (folder / "data/adc").mkdir()
        (folder / "data/adc/adc_np.pheno").write_bytes(b"id\tplaceholder\nX\t-1\n")
        (d / "rosmap_adc.kin0").write_bytes(pairs.read_bytes())
        (folder / "source.R").write_bytes(script)
        subprocess.run([args.rscript, "--vanilla", "source.R"], cwd=folder, check=True, timeout=90)
        reference = (d / "rosmap_adc_related.txt").read_bytes().replace(b"\r\n", b"\n")
        text = (result / "second-ids.txt").read_bytes().replace(b"\r\n", b"\n")
        expected = "".join(r["FID2"] + " " + r["ID2"] + "\n" for r in table(pairs)).encode()
        assert text == expected and (reference == text) == exact
        projections[name] = dict(rows=len(table(pairs)), agrees=exact,
                                 java=hashlib.sha256(text).hexdigest(), r=hashlib.sha256(reference).hexdigest())
        if not exact:
            assert reference == b"2 3\n" and text == b"002 003\n"

    def check_partition(d, roster, truth, prefer, also_validate=True):
        groups = {(r["FID"], r["IID"]): r["GROUP"] for r in table(roster)}
        drop = {p for pair in truth for p in pair if groups[p] != prefer}
        assert len(drop) == len(truth)
        assert ids(d / "remove.tsv") == [p for p in groups if p in drop]
        if also_validate:
            assert {key(r) for r in table(d / "review.tsv")} == truth

    archive = root / "archived"
    archive.mkdir()
    with zipfile.ZipFile(CONTROLS) as z:
        lab = "synthetic/bundles/2.2.7-"
        for ext in ("fam","bed","bim"):
            f = "/inputs/cohort." + ext
            data = z.read(lab + "windows-own-duplicate.bundle" + f)
            assert data == z.read(lab + "windows-own-kinship.bundle" + f)
            (archive / ("cohort." + ext)).write_bytes(data)
        for system in ("linux","windows"):
            for op, ext in (("duplicate","con"),("kinship","kin0")):
                entry = lab + system + "-own-" + op + ".bundle/results/original." + ext
                (archive / (system + "." + ext)).write_bytes(z.read(entry))
    fam = [s.split()[:2] for s in (archive / "cohort.fam").read_text().splitlines()]
    assert len(fam) == 16
    (archive / "roster.tsv").write_bytes(("FID\tIID\tGROUP\n" + "".join(
        f"{f}\t{i}\t{'A' if j % 2 == 0 else 'B'}\n" for j,(f,i) in enumerate(fam))).encode())
    (archive / "truth.tsv").write_bytes((HEAD + "GROUP_B\tS1\tGROUP_A\tS0\tsame-person\n").encode())
    for label, base, expected in (("synthetic",archive,1), ("public",panel,4)):
        roster, review, bed = base / "roster.tsv", base / "truth.tsv", base / "cohort.bed"
        truth = {key(r) for r in table(review)}
        assert len(truth) == expected
        for typ, opts in (("con", ["--duplicate"]), ("seg", ["--ibdseg","--degree","2"])):
            name = label + "-" + typ
            # Direct invocation with the authors' switches, independent of the Java runner.
            direct = root / ("direct-" + name)
            direct.mkdir()
            for ext in ("bed","bim","fam"):
                (direct / ("cohort."+ext)).write_bytes((base / ("cohort."+ext)).read_bytes())
            proc = subprocess.run([args.king,"-b","cohort.bed",*opts,"--prefix","raw"], cwd=direct,
                                  capture_output=True,timeout=180,check=True)
            assert b"KING 2.2.7 " in proc.stdout and b"KING ends at" in proc.stdout
            raw = direct / ("raw." + typ)
            assert not (direct / "raw.kin0").exists()
            assert len(table(raw)) == expected and {key(r) for r in table(raw)} == truth
            if typ == "con":
                if base == archive:
                    for system in ("windows","linux"):
                        assert table(raw) == table(archive / (system + ".con"))
                for r in table(raw):
                    n = 8145 if base == archive else 53960
                    assert [int(r[k]) for k in ("N","N_IBS0","N_IBS1","N_IBS2")] == [n,0,0,n]
                    assert all(float(r[k]) == 1 for k in ("Concord","HomConc","HetConc"))
            else:
                for r in table(raw):
                    assert r["InfType"] == "Dup/MZ"
                    assert [float(r[k]) for k in ("IBD1Seg","IBD2Seg","PropIBD")] == [0.,1.,1.]
            d = execute(name, "king227", bed, roster, "B", review, 0, "--report",typ,"--king",args.king)
            assert raw.read_bytes() == (d / ("original." + typ)).read_bytes()
            assert not list(d.glob("king-private-*"))
            check_partition(d, roster, truth, "B")
            opposite = execute(name + "-reverse", typ, raw, roster, "A", review)
            check_partition(opposite, roster, truth, "A")
            groups = {p:r["GROUP"] for p,r in zip(ids(roster),table(roster))}
            seconds = [(r["FID2"],r["ID2"]) for r in table(raw)]
            screens[name] = dict(arguments=opts, pairs=expected, original_sha256=sha(raw),
                                 second_in_preferred=sum(groups[p]=="B" for p in seconds))
            if base == panel:
                assert screens[name]["second_in_preferred"] == 2

    # The first twelve FAM entries are distinct. Each SNP has three bytes instead of seven.
    unique = root / "unique"
    unique.mkdir()
    packed = (panel / "cohort.bed").read_bytes()
    assert len(packed) == 3 + 53960 * 7
    (unique / "cohort.bed").write_bytes(packed[:3] + b"".join(
        packed[i:i+3] for i in range(3,len(packed),7)))
    (unique / "cohort.bim").write_bytes((panel / "cohort.bim").read_bytes())
    for name, n in (("cohort.fam",12), ("roster.tsv",13)):
        (unique / name).write_bytes(b"".join((panel / name).read_bytes().splitlines(keepends=True)[:n]))
    proc = subprocess.run([args.king,"-b","cohort.bed","--duplicate","--prefix","raw"],
                          cwd=unique, capture_output=True,timeout=180,check=True)
    assert b"No duplicates are found" in proc.stdout and table(unique / "raw.con") == []
    no_match = execute("no-match", "king227", unique/"cohort.bed",unique/"roster.tsv","B",
                       None,0,"--king",args.king,"--report","con")
    assert (no_match/"original.con").read_bytes() == (unique/"raw.con").read_bytes()
    assert "king_no_duplicates_reported: true" in (no_match/"manifest.yaml").read_text()
    assert "Header only" in (no_match/"WARNINGS.md").read_text()
    all_kept = execute("no-match-reviewed","con",unique/"raw.con",unique/"roster.tsv","B",no_match/"review.tsv")
    assert len(ids(all_kept/"keep.tsv")) == 12 and not ids(all_kept/"remove.tsv")
    screens["unique-con"] = dict(arguments=["--duplicate"], pairs=0, original_sha256=sha(unique/"raw.con"))

    kin = archive / "linux.kin0"
    roster = archive / "roster.tsv"
    linux = execute("linux", "kin0", kin, roster, "B")
    r_export("linux", kin, linux)
    assert len(table(kin)) == 118
    execute("headerless", "kin0", archive/"windows.kin0", roster,"B",None,2)
    example = EX / "kin0.tsv"
    members = EX / "roster.tsv"
    reviewed = execute("guide","kin0",example,members,"NACC",EX / "review.tsv")
    assert ids(reviewed / "remove.tsv") == [("R1","r101")]
    assert [r["FID"] for r in table(reviewed / "members.tsv")
            if r["DIFFERS_FROM_SECOND_ID_EXCLUSION"] == "true"] == ["R1","N1","R2"]
    r_export("guide", example, reviewed)
    preview = execute("preview","kin0",example,members,"NACC")
    execute("pending","kin0",example,members,"NACC",preview/"review.tsv",3)
    # data.table defaults can silently convert digit strings. Java retains the literal roster.
    nums, numeric = root / "numeric.tsv", root / "digits.kin0"
    nums.write_bytes(b"FID\tIID\tGROUP\n000\t001\tA\n002\t003\tB\n")
    numeric.write_bytes(b"FID1\tID1\tFID2\tID2\n000\t001\t002\t003\n")
    digit_output = execute("digits","kin0",numeric,nums,"B")
    r_export("digits",numeric,digit_output,False)
    # A repeated unordered pair has one review decision but multiple second-ID rows.
    repeated = root / "repeated.kin0"
    repeated.write_bytes(example.read_bytes()+b"N1\tn101\tR1\tr101\t0.500\n")
    rep = execute("reversed","kin0",repeated,members,"NACC",EX/"review.tsv")
    r_export("reversed",repeated,rep)
    assert ids(rep/"remove.tsv") == ids(reviewed/"remove.tsv")
    assert len(table(rep/"review.tsv")) == 3
    twin = root / "twin.tsv"
    twin.write_bytes((HEAD + "GROUP_B\tS1\tGROUP_A\tS0\tkeep-second\n").encode())
    choice = execute("twin","con",archive/"windows.con",roster,"B",twin)
    assert ids(choice/"remove.tsv") == [("GROUP_B","S1")]
    execute("missing","con",archive/"absent.con",roster,"B",None,3)
    execute("unknown","kin0",example,roster,"B",None,2)
    execute("wrong-type","kin0",root/"public-seg/original.seg",panel/"roster.tsv","A",None,2)
    for name,exe,code in (("unavailable",root/"absent.exe",3), ("unrecognized",members,2)):
        execute(name,"king227",panel/"cohort.bed",panel/"roster.tsv","B",None,code,
                "--king",exe,"--report","con")
    execute("roster-mismatch","king227",panel/"cohort.bed",roster,"B",None,2,
            "--king",args.king,"--report","seg")
    conflict = root / "conflict.tsv"
    conflict.write_bytes((EX/"review.tsv").read_bytes().replace(b"R3\tr103\tN1\tn101\tdistinct",
                                                                 b"R3\tr103\tN1\tn101\tkeep-first"))
    execute("conflict","kin0",example,members,"NACC",conflict,2)
    result = dict(jar_sha256=sha(jar), verifier_sha256=sha(Path(__file__)),
                  panel_script_sha256=sha(Path(__file__).with_name("panel.py")),
                  paper_guide_sha256=sha(DOC/"king-cohorts/PAPERS.md"), control_archive_sha256=sha(CONTROLS),
                  king_windows_sha256=KING, source_archive_sha256=RELEASE,
                  source_R_sha256=r_hash, source_shell_sha256=sh_hash, reference_versions=versions,
                  historical_cohort_reproduced=False, panel=population, screens=screens, projections=projections,
                  comparisons=successes, recovery=errors)
    (root / "checked.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(len(successes),"successful operations,",len(errors),"recovery checks,",len(screens),"direct KING comparisons")
    print(versions,projections)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to run all assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["java","jar","king","rscript","archive","data","out"]:
        parser.add_argument("--"+arg, required=True, type=lambda p: Path(p).resolve())
    run(parser.parse_args())
