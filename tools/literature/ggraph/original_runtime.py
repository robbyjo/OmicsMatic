"""Freeze a qualified Linux ggraph installation or restore its exact conda-forge packages."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def snapshot(prefix, lock):
    rows = []
    for p in sorted((prefix / "conda-meta").glob("*.json")):
        pkg = json.loads(p.read_text())
        rows.append([pkg[k] for k in ("name", "version", "build", "url", "sha256", "md5")])
    if not any(r[:2] == ["r-ggraph", "2.1.0"] for r in rows):
        raise ValueError("The prefix must contain original ggraph 2.1.0")
    with lock.open("x", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["name","version","build","url","sha256","md5"])
        out.writerows(rows)


def restore(prefix, lock, cache, micromamba):
    if prefix.exists():
        raise FileExistsError("Choose a new runtime prefix")
    cache.mkdir(parents=True, exist_ok=True)
    with lock.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    def stage(r):
        if not r["url"].startswith("https://conda.anaconda.org/conda-forge/"):
            raise ValueError("The restore lock contains a non-conda-forge URL")
        path = cache / r["url"].split("/conda-forge/")[1]
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.is_file():
            temp = path.with_suffix(path.suffix + ".partial")
            with urllib.request.urlopen(r["url"], timeout=120) as inp, temp.open("xb") as out:
                while chunk := inp.read(1 << 20):
                    out.write(chunk)
            if digest(temp) != r["sha256"]:
                raise ValueError(f"Public package checksum differs: {path.name}")
            temp.rename(path)
        if digest(path) != r["sha256"]:
            raise ValueError(f"Cached package checksum differs: {path.name}")
        return path.as_uri()+"#"+r["md5"]
    with ThreadPoolExecutor(6) as pool:
        packages = list(pool.map(stage,rows))
    explicit = cache / "ggraph-explicit.txt"
    explicit.write_text("@EXPLICIT\n"+"\n".join(packages)+"\n")
    env = dict(os.environ, MAMBA_ROOT_PREFIX=str(cache/"solver"))
    subprocess.run([micromamba,"create","--no-rc","--offline","-y","-p",prefix,"-f",explicit],env=env,check=True)
    installed = {p["name"]:(p["version"],p["build"],p["md5"]) for p in
                 (json.loads(f.read_text()) for f in (prefix/"conda-meta").glob("*.json"))}
    if installed != {r["name"]:(r["version"],r["build"],r["md5"]) for r in rows}:
        raise ValueError("Restored package inventory differs from the qualified prefix")
    subprocess.run([prefix/"bin/Rscript","--vanilla","-e",
        'library(ggraph); stopifnot(as.character(packageVersion("ggraph"))=="2.1.0",as.character(packageVersion("igraph"))=="2.0.3")'],check=True)


def audit(prefix, restored, source, lock, out):
    import tempfile
    import tarfile
    if digest(source) != "686fdb22dc4f613273fb755ec42399a208b4d10348eecd1a217afd4612245c1f":
        raise ValueError("Archive differs from the original ggraph 2.1.0")
    with lock.open() as fh:
        locked = list(csv.DictReader(fh, delimiter="\t"))
    inventory = {r["name"]: (r["version"],r["build"],r["md5"]) for r in locked}
    with tempfile.TemporaryDirectory() as td, tarfile.open(source,"r:gz") as tar:
        member = "ggraph/data/highschool.rda"
        fixture = Path(td) / "highschool.rda"
        fixture.write_bytes(tar.extractfile(member).read())
        check = '''
          packages <- c("ggraph","igraph","ggplot2","ggforce","tidygraph","ggrepel","graphlayouts",
                        "scales","farver","svglite","jsonlite")
          versions <- vapply(packages,function(p) as.character(packageVersion(p)),character(1))
          env <- new.env()
          load(commandArgs(TRUE)[1],envir=env)
          data("highschool",package="ggraph",envir=environment())
          stopifnot(identical(highschool,env$highschool))
          cat(jsonlite::toJSON(list(r=as.character(getRversion()),packages=as.list(versions),
              nominations=nrow(highschool),vertices=length(unique(c(highschool$from,highschool$to))),
              by_year=as.list(table(highschool$year))),auto_unbox=TRUE))
        '''
        observed = []
        for installation in (prefix, restored):
            actual = [json.loads(f.read_text()) for f in (installation/"conda-meta").glob("*.json")]
            if {p["name"]:(p["version"],p["build"],p["md5"]) for p in actual} != inventory:
                raise ValueError("Runtime package inventory differs from lock")
            observed.append(json.loads(subprocess.check_output([installation/"bin/Rscript","--vanilla",
                                                               "-e",check,fixture])))
        if observed[0]!=observed[1] or observed[0]["nominations"]!=506 or observed[0]["vertices"]!=70:
            raise ValueError("Original dataset or runtime differs from independent restoration")
        report={"status":"PASS","cran_version":"2.1.0","source_sha256":digest(source),
                "source_license":"MIT + file LICENSE","copyright_holder":"Thomas Lin Pedersen",
                "source_license_sha256":hashlib.sha256(tar.extractfile("ggraph/LICENSE").read()).hexdigest(),
                "fixture_member":member,"fixture_sha256":digest(fixture),"original":observed[0],
                "lock_name":lock.name,"lock_sha256":digest(lock),"locked_packages":len(locked),
                "new_prefix_restored_and_inventories_equal":True,
                "installed_fixture_identical_to_original_cran_rda_in_both_prefixes":True}
    with out.open("x") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for key, names in (("snapshot",("prefix","lock")), ("restore",("prefix","lock","cache","micromamba")),
                       ("audit",("prefix","restored","source","lock","out"))):
        sub = commands.add_parser(key)
        for name in names:
            sub.add_argument(name,type=lambda s:Path(s).resolve())
    args = vars(parser.parse_args())
    command = args.pop("command")
    {"snapshot":snapshot,"restore":restore,"audit":audit}[command](**args)
