"""Install a private BridgePRS publication-era runtime from four verified upstream reference files."""
import argparse
import hashlib
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tarfile
import tempfile
import zipfile


COMMIT = "e441bccdc5b831b9e32796933ade05acd3c55e99"
SOURCE = f"BridgePRS-{COMMIT}.tar.gz"
PLINK = "plink1.9_1.90~b7.2-231211-1_amd64.deb"
PAPER = "BridgePRS-0.1.zip"
PAPER_SHA = "fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b"
ARCHIVES = {
    PAPER: ("caa1332d4664f5159519fe9bd4b26d5ffaac2277945bc743508045c7d1e3369e",
            "https://zenodo.org/api/records/8385984/files/clivehoggart/BridgePRS-0.1.zip/content"),
    SOURCE: ("1f85bfd9a56543dacf2a5ebea588fc813934749cb1685f69f0114e38466d8f02",
             f"https://codeload.github.com/clivehoggart/BridgePRS/tar.gz/{COMMIT}"),
    PLINK: ("e450cd0a67fd892abf1e34fe7143be19125eaca292201aa0c886f21b72fd3b54",
            "https://archive.ubuntu.com/ubuntu/pool/universe/p/plink1.9/" + PLINK),
    "crochet_2.3.0.tar.gz": ("d843444bec547a6c691631931bc68b47c1572bc8935242c992d982cd8c53727f",
                              "https://cran.r-project.org/src/contrib/crochet_2.3.0.tar.gz"),
    "BEDMatrix_2.0.4.tar.gz": ("53944ba9290d57525fd75751f575a882edc432183495bed15e5476499e82b337",
                                "https://cran.r-project.org/src/contrib/BEDMatrix_2.0.4.tar.gz"),
}


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def restore_source(archive, prefix, example_data):
    if archive.name == PAPER:
        with zipfile.ZipFile(archive) as z:
            for item in z.infolist():
                path = PurePosixPath(item.filename)
                if path.parts[0] != "clivehoggart-BridgePRS-fc7eb56" or ".." in path.parts:
                    raise ValueError("Unexpected Zenodo archive path")
                if item.is_dir():
                    continue
                rel = PurePosixPath(*path.parts[1:])
                if rel.parts[0] == "data" and example_data:
                    dest = example_data.joinpath(*rel.parts[1:])
                elif rel.parts[0] == "src" or str(rel) in {"bridgePRS","LICENSE"}:
                    dest = prefix.joinpath(*rel.parts)
                else:
                    continue
                dest.parent.mkdir(parents=True, exist_ok=True)
                with z.open(item) as inp, dest.open("xb") as out:
                    shutil.copyfileobj(inp, out)
                dest.chmod(0o700 if dest.name == "bridgePRS" or rel.suffix == ".sh" else 0o600)
        return
    with tarfile.open(archive, "r:gz") as tar:
        for m in tar:
            if not m.isfile():
                continue
            path = PurePosixPath(m.name)
            if not path.parts or path.parts[0] != "BridgePRS-" + COMMIT or ".." in path.parts:
                raise ValueError("Unexpected upstream archive path")
            rel = PurePosixPath(*path.parts[1:])
            if rel.parts[0] == "data" and example_data:
                dest = example_data.joinpath(*rel.parts[1:])
            elif rel.parts[0] == "src" or str(rel) in {"bridgePRS", "LICENSE"}:
                dest = prefix.joinpath(*rel.parts)
            else:
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(m) as inp, dest.open("xb") as out:
                shutil.copyfileobj(inp, out)
            dest.chmod(0o700 if m.mode & 0o111 or rel.name == "bridgePRS" else 0o600)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--release", choices=["0.1", "2023-11-13"], default="0.1")
    ap.add_argument("--inputs", required=True, type=Path)
    ap.add_argument("--runtime", required=True, type=Path)
    ap.add_argument("--example-data", type=Path, help="optional fresh directory for the authors' example")
    args = ap.parse_args()
    inputs, final = args.inputs.resolve(strict=True), args.runtime.absolute()
    archive = PAPER if args.release == "0.1" else SOURCE
    for name in (archive, PLINK, "crochet_2.3.0.tar.gz", "BEDMatrix_2.0.4.tar.gz"):
        expected, url = ARCHIVES[name]
        if sha(inputs/name) != expected:
            raise ValueError("Incorrect upstream archive: " + name)
    if final.is_symlink() or final.exists() or args.example_data and args.example_data.exists():
        raise FileExistsError("Use fresh installation and example-data paths")
    final.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=final.parent) as work:
        stage = Path(work)/"runtime"
        stage.mkdir()
        # Keep the optional examples out of the deployed software directory.
        example = Path(work)/"data" if args.example_data else None
        restore_source(inputs/archive, stage, example)
        plink = Path(work)/"plink-package"
        subprocess.run(["dpkg-deb", "-x", str(inputs/PLINK), str(plink)], check=True)
        (stage/"bin").mkdir()
        shutil.copy2(plink/"usr/lib/debian-med/bin/plink1.9", stage/"bin/plink")
        shutil.copy2(plink/"usr/share/doc/plink1.9/copyright", stage/"bin/PLINK-COPYRIGHT")
        lib = stage/"Rlib"
        lib.mkdir()
        env = dict(os.environ, R_LIBS_USER=str(lib))
        for name in ("crochet_2.3.0.tar.gz", "BEDMatrix_2.0.4.tar.gz"):
            subprocess.run(["R", "CMD", "INSTALL", "-l", str(lib), str(inputs/name)], env=env, check=True)
        verify = 'p <- c("data.table","optparse","MASS","boot","parallel","BEDMatrix","crochet","doMC","glmnet"); stopifnot(all(vapply(p, requireNamespace, logical(1), quietly=TRUE)))'
        subprocess.run(["Rscript", "--vanilla", "-e", verify], env=env, check=True)
        if example:
            args.example_data.parent.mkdir(parents=True, exist_ok=True)
            example.rename(args.example_data)
        stage.rename(final)
    print(final)


if __name__ == "__main__":
    main()
