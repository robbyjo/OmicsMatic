"""Rebuild upstream controls in a new private directory. Use trusted, pinned sources only."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def prepare(args):
    refs, d, python, ldsc = args.refs, args.out, args.python, args.ldsc
    for p, digest in PINS.items():
        assert sha(refs/p) == digest, p
    for p, digest in LDSC.items():
        assert sha(ldsc/p) == digest, p
    d.mkdir()
    env = dict(os.environ, PATH=str(python.parent)+os.pathsep+os.environ["PATH"],
               PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", MKL_NUM_THREADS="1")
    # The original wrapper runs 'python' via a shell. Use only fixed, space-free relative arguments.
    assert Path(shutil.which("python", path=env["PATH"])).samefile(python)
    assert subprocess.check_output([python, "-c", "import sys;print(sys.version_info[0])"], env=env).strip()==b"2"

    def run(script, *argv, failure=False):
        p = subprocess.run([python, refs/script, *argv], cwd=d, capture_output=True, env=env, timeout=1800)
        if failure:
            assert p.returncode and b"Expected PLINK score header" in p.stderr, p.stderr[-400:]
        else:
            assert not p.returncode, (p.stdout[-600:], p.stderr[-800:])

    (d/"ldsc").mkdir()
    for name in LDSC:
        (d/"ldsc"/name).parent.mkdir(exist_ok=True)
        shutil.copyfile(ldsc/name, d/"ldsc"/name)
    with tarfile.open(refs/"eur_w_ld_chr.tar.gz") as tar:
        (d/"eur").mkdir()
        for name in ["w_hm3.snplist"]+[f"{i}.l2.{s}" for i in range(1,23) for s in ("M_5_50","ldscore.gz")]:
            b = tar.extractfile("eur_w_ld_chr/"+name).read()
            (d/"eur"/name).write_bytes(b)
    for x in "ABC":
        shutil.copyfile(refs/f"trait{x}.txt", d/f"trait{x}.txt")
        for method in ("OLS","SBLUP"):
            (d/method).mkdir(exist_ok=True)
            shutil.copyfile(refs/f"{method}-trait{x}.profile", d/method/f"trait{x}.profile")

    for target, group in [("estimates","ABC"),("pair","AB")]:
        print("Fitting", group, flush=True)
        (d/target).mkdir()
        run("ldsc_wrapper.py","--out",target,"--files",*[f"trait{x}.txt" for x in group],
            "--ldscpath","ldsc/","--snplist","eur/w_hm3.snplist","--ref_ld","eur/","--w_ld","eur/")
    for tag, group, method, params, flags in CASES:
        print("Combining",tag, flush=True)
        files = [f"trait{x}.txt" if method=="beta" else f"{method}/trait{x}.profile" for x in group]
        run("smtpred.py", "--h2file", params+"/ldsc_h2s.txt", "--rgfile", params+"/ldsc_rgs.txt",
            "--nfile", params+"/ldsc_ns.txt", "--out", tag, *flags,
            "--betafiles" if method=="beta" else "--scorefiles", *files)
    run("smtpred.py","--h2","0.5","0.5","0.5","--rg","0.5","0.5","0.5",
        "--n","1e5","1e5","1e5","--out","equal","--scorefiles",*[f"OLS/trait{x}.profile" for x in "ABC"])
    # Literal R048 profile header versus an otherwise identical SCORE file.
    for x in "AB":
        body = (d/f"OLS/trait{x}.profile").read_bytes().replace(b"SCORE", b"SCORESUM", 1)
        (d/f"trait{x}.profile").write_bytes(body)
    run("smtpred.py","--out","literal","--h2","0.4","0.3","--n","10000","20000","--rg","0.2",
        "--scorefiles","traitA.profile","traitB.profile", failure=True)
    (d/"prepared.json").write_text(json.dumps({p.name:sha(p) for p in d.iterdir()
        if p.suffix in (".weights",".variances",".score",".beta") and p.stem!="literal"}, indent=2))


CASES = [
    ("proximal","AB","OLS","pair",[]),
    ("reverse","BA","OLS","pair",[]),
    ("all","ABC","OLS","estimates",["--alltraits"]),
    ("blup","ABC","SBLUP","estimates",["--alltraits","--blup","--meff","75000"]),
    ("effects","ABC","beta","estimates",["--alltraits"]),
]

PINS = {
    "smtpred.py": "a81e86418481c09d1a07a61075effadbcdef9c24630c4d35c636e0807e9fa298",
    "ldsc_wrapper.py": "85a11bbeb1d48be03982fa5ba0a4c73a68c2ece5902d6796a251f702f1184100",
    "README.md": "89fbf8c99b000e6c26fafe47b549a530086a64e1cf518ddb9bce83f2e28fee06",
    "ldsc_ns.txt": "a410e1e31a90c2f8dcc12c9bebc27b3eb7908d8acc35875b15277b49e7738690",
    "ldsc_h2s.txt": "384e95cbad5581b9a430d844ae0fc3ea521e69c99d211362123a9c3f64b992d5",
    "ldsc_rgs.txt": "f97360f7f9d30d4fed76cd28a5f9d1f66b6d8e6abe289ff3393f5036c0da5393",
    "OLS-traitA.profile": "5d369e55f987791c93e2a31acdc8a60aa781bae86051e03fc606c84e79f7f9e1",
    "OLS-traitB.profile": "56791b11a8298a47b3585833ed5b6a3e839fe3e48f77dc336a54dcd7d0d2fc51",
    "OLS-traitC.profile": "0a79792578c861792bbf6de3daf8067edfd0f0f09f30041ff45691fdbc92c406",
    "SBLUP-traitA.profile": "27b9cbb3f8d348e33482ce181fe41943ed64047c4ee0212bce2ae982ca95aaef",
    "SBLUP-traitB.profile": "18182e6d879bded10be8fbe2f9dcca547227ffb85739f6cc7b51ec0d92180e93",
    "SBLUP-traitC.profile": "d18daaf30d523bac0cd014e4becc8edce5066e5d0ddc5e16f2d7f87b7a567e38",
    "traitA.txt": "71cfb4ab56871b14b9f20992c4ade8f907ed2badc733fb1ac46c8528cbe453a2",
    "traitB.txt": "902b2ba7f90a25b6eb2a42593646350ea4cfc9d464709ac4c150609a7ea2f571",
    "traitC.txt": "81be37c82b386daede4b9ce32d31e1e1447d8149db4b97fade554a067120fe96",
    "eur_w_ld_chr.tar.gz": "9537f00eb0d163a935aaa2cf04b358b7cf21852279b9c7925802526f6060b069"
}
LDSC = {
    "LICENSE": "d62f065830aa3739cc031156b9690805c7b2e811b4a178c8b4acd8725d561c94",
    "README.md": "f53daa5fdd1ee6ca5ec4c3b75eafe83b9c858a5698cc02e8cf9441fcb6a4cf7e",
    "environment.yml": "65f63d93f9144fa8c17a71ab2c273760baa16f60e3eee9ba00bbfad7d0c56c41",
    "ldsc.py": "db62a866856abd47f29099d638093e6d84b0164beb39c7b1b20161e311d8a163",
    "ldscore/__init__.py": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "ldscore/irwls.py": "e9cb23e51440194333b6168bba0fc2800f6dbee65917ca97fcd1a9e53cbc9ab7",
    "ldscore/jackknife.py": "ced2ad44cdd065f9f93c233ce3df8ea93ac28735ca19ebda93ca29a9f8af4ddf",
    "ldscore/ldscore.py": "a5bb94b2050a1a34fa209c800cfb23724d8e1360af6764e238f5b1737db847e9",
    "ldscore/parse.py": "21c038d90840061a39b8e56a3195cc7e3ea8709b3d2e52a2f96f98f20ede965c",
    "ldscore/regressions.py": "024e230569e71e9b2e25a5368d0266c345fc34b892ed2bcd7416c3a1f149dc42",
    "ldscore/sumstats.py": "7ea98f9b46f8e9d18bae85010baacad57c3308e37c6f8fadc50a854835ae7aca",
    "munge_sumstats.py": "4de9e61cb23ea854d7809fded7c214f3088f7539f95d0114560964313ee8df97"
}

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("refs","python","ldsc","out"):
        p.add_argument("--"+name, type=lambda s:Path(s).resolve(), required=True)
    prepare(p.parse_args())
