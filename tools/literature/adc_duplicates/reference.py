# SPDX-License-Identifier: GPL-3.0-or-later
"""Private controls for the ADC ID review. No original participant data are required."""
import hashlib
import os
from pathlib import Path
import random
import shutil
import subprocess
import zipfile

PREFIX = "lincoln-shade-np_phewas-511a384/code/prep/adc/"
RELEASE = "5995ae4b0997e04da92474023d2b42b63546351b1d8d889875e97e8219ad67d9"
KING = "bb536db9d357af51d92c626c981f235f9a6b03f5bbf325ad070122b3d1b0b483"
SCRIPTS = ("01a_dup_list.R", "01b_dup_naccid_list.R", "01c_rename_psam.R")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def run(d, *args, code=0):
    env = dict(os.environ, LC_ALL="C", LANG="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    process = subprocess.run(args, cwd=d, env=env, capture_output=True, timeout=150)
    if process.returncode != code:
        raise RuntimeError((args[0], process.returncode, process.stdout[-600:], process.stderr[-1000:]))
    return (process.stdout + process.stderr).decode("utf8", errors="replace")


def original(args, root):
    if sha(args.archive) != RELEASE:
        raise ValueError("Supply np_phewas v0.11 from Zenodo record 11090130")
    check = ('p <- c("data.table","magrittr","stringi","pacman");'
             'stopifnot(all(vapply(p,requireNamespace,logical(1),quietly=TRUE)));'
             'cat(R.version.string, vapply(p,function(x)as.character(packageVersion(x)),character(1)))')
    # All packages must be available before calling the original pacman::p_load.
    versions = run(root, args.rscript, "--vanilla", "-e", check).strip()
    with zipfile.ZipFile(args.archive) as z:
        scripts = {s: z.read(PREFIX + s) for s in (*SCRIPTS, "01_remove_dup_iids.sh")}
    hashes = {s: digest(b) for s, b in scripts.items()}
    for old, new in [(b"/data_global/nacc/investigator_nacc56.csv", b"uds.tsv"),
                     (b"/data_global/nacc/fardo09062019.csv", b"mds.tsv")]:
        assert scripts[SCRIPTS[0]].count(old) == 1
        scripts[SCRIPTS[0]] = scripts[SCRIPTS[0]].replace(old, new)
    return scripts, {"source_sha256": hashes, "versions": versions, "rscript_sha256": sha(args.rscript),
                     "relocated_01a_sha256": digest(scripts[SCRIPTS[0]])}


def synthetic(d, extra):
    # Only simulated diploid hard calls. 4 pairs, 52 independent records, plus an optional name collision.
    rng = random.Random(130)
    names = [f"01_NACC{i}" for i in range(1, 61)]
    if extra:
        names.append("02_NACC1")
    with (d / "panel.vcf").open("w", encoding="ascii", newline="\n") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=10000000>\n"
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for i in range(1, 8193):
            p = 0.01 if i % 41 == 0 else 0.3
            row = [("0/0", "0/1", "1/1")[(rng.random() < p) + (rng.random() < p)] for _ in names]
            for j in (1, 3, 5, 7):
                row[j] = "./." if i % (131 + j) == 0 else row[j-1]
            f.write(f"1\t{i*1000}\trs{i}\tG\tA\t.\tPASS\t.\tGT\t" + "\t".join(row) + "\n")
    return names


def screen(args, d, extra):
    if sha(args.king) != KING:
        raise ValueError("Supply the pinned Windows KING 2.2.7 executable privately")
    names = synthetic(d, extra)
    plink2 = [args.plink2, "--threads", "1", "--memory", "1024"]
    run(d, *plink2, "--vcf", "panel.vcf", "--make-pgen", "--out", "adc_rsid")
    run(d, *plink2, "--pfile", "adc_rsid", "--maf", "0.05", "--make-bed", "--out", "adc_maf05")
    run(d, args.king, "-b", "adc_maf05.bed", "--duplicate", "--cpus", "1", "--prefix", "adc_dup")
    pairs = [s.split()[:4] for s in (d / "adc_dup.con").read_text().splitlines()[1:]]
    assert len(pairs) == 4 and {frozenset([a, b]) for _, a, _, b in pairs} == {
        frozenset(names[i:i+2]) for i in range(0, 8, 2)}
    selected = [f"{r[j]} {r[j+1]}\n" for j in (0, 2) for r in pairs]
    (d / "ids.tmp").write_bytes("".join(selected).encode())
    run(d, args.plink, "--bfile", "adc_maf05", "--missing", "--keep", "ids.tmp",
        "--threads", "1", "--memory", "512", "--out", "adc_dup")
    kept = len((d / "adc_maf05.bim").read_text().splitlines())
    assert 0 < kept < 8192
    return names, {"samples": len(names), "pairs": len(pairs), "variants": 8192, "maf05_variants": kept,
                   "con_sha256": sha(d / "adc_dup.con"), "imiss_sha256": sha(d / "adc_dup.imiss")}


def after01a(args, d, names, extra):
    expected = [name for i, name in enumerate(names, 1) if i not in (2, 3, 5, 7, 8)]
    plink2 = [args.plink2, "--threads", "1", "--memory", "1024"]
    opts = []
    if extra:
        # A known SEX exposes the headerless two-column interpretation.
        (d / "sex.tsv").write_bytes(("#IID\tSEX\n" + "".join(s + "\t1\n" for s in names)).encode())
        opts = ["--update-sex", "sex.tsv"]
    run(d, *plink2, "--pfile", "adc_rsid", *opts, "--remove", "tmp/adc_dup_remove.tmp",
        "--make-pgen", "--out", "tmp/adc_no_dup")
    post = d / "tmp/adc_no_dup.psam"
    assert [r.split()[0] for r in post.read_text().splitlines()[1:]] == expected
    return post, expected


def check_branch(args, d, expected, extra):
    dup = d / "tmp/adc_dup_naccid.tmp"
    assert dup.exists() == extra
    if extra:
        assert dup.read_text().splitlines() == ["02_NACC1 1"]
        # Exact script branch, confined to the fresh synthetic fileset.
        run(d, args.plink2, "--threads", "1", "--memory", "1024", "--pfile", "tmp/adc_no_dup",
            "--remove", "tmp/adc_dup_naccid.tmp", "--make-bed", "--out", "tmp/adc_no_naccid_dups")
        actual = [s.split()[1] for s in (d / "tmp/adc_no_naccid_dups.fam").read_text().splitlines()]
        assert actual == expected and "02_NACC1" in actual
        assert all(not (d / ("tmp/adc_no_naccid_dups." + ext)).exists() for ext in ("pgen","pvar","psam"))
        return {"remaining": len(actual), "duplicate_still_present": True,
                "matching_pgen_created": False, "01c_skipped": True}
    for ext in ("pgen", "pvar", "psam"):
        shutil.copyfile(d / ("tmp/adc_no_dup." + ext), d / ("tmp/adc_no_naccid_dups." + ext))
    run(d, args.rscript, "--vanilla", SCRIPTS[2])
    actual = (d / "tmp/adc_no_naccid_dups.psam").read_text().splitlines()[1:]
    assert [s.split()[1] for s in actual] == [s.split("_")[-1] for s in expected]
    run(d, args.plink2, "--threads", "1", "--memory", "1024", "--pfile", "tmp/adc_no_naccid_dups",
        "--write-samples", "--out", "check")
    assert [s.split()[1] for s in (d / "check.id").read_text().splitlines()[1:]] == [
        s.split("_")[-1] for s in expected]
    return {"remaining": len(actual), "renamed_psam_read_by_plink2": True}
