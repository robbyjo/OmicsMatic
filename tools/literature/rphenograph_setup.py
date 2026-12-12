"""Install the two pinned Rphenograph source packages into a new private R library."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
from urllib.request import Request, urlopen

SOURCES = {
    "RANN_2.6.2.tar.gz": (
        "https://cran.r-project.org/src/contrib/Archive/RANN/RANN_2.6.2.tar.gz",
        "6ef7d5b555ab6b051da86896aeb4d18e8174b22dbe2fc1543888d3b88d9b9772"),
    "Rphenograph_0.99.1.tar.gz": (
        "https://codeload.github.com/JinmiaoChenLab/Rphenograph/tar.gz/0298487f0ee13aac55eb77d19992f6bd878ba2fc",
        "30d552fffb72b354acce8920742b068eac7481a9a4a0d7100056dc753b2dca00"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New private R library")
    parser.add_argument("--r", default="R", help="R executable, with CMD INSTALL support")
    args = parser.parse_args()
    library = args.out.absolute()
    if library.exists():
        parser.error("Use a new output directory for the private library")
    library.parent.mkdir(parents=True, exist_ok=True)
    versions = 'for (p in c("RANN","Rphenograph","igraph","ggplot2","Rcpp")) cat(p,as.character(packageVersion(p)),"\\n")'
    with tempfile.TemporaryDirectory(dir=library.parent) as tmp:
        root = Path(tmp)
        staged = root / "library"
        staged.mkdir()
        env = dict(os.environ, R_LIBS_USER=str(staged))
        check = 'missing <- c("igraph","ggplot2","Rcpp")[!vapply(c("igraph","ggplot2","Rcpp"),requireNamespace,logical(1),quietly=TRUE)]; if(length(missing)) stop("Install missing R dependencies: ",paste(missing,collapse=", "))'
        subprocess.run([args.r, "--vanilla", "--slave", "-e", check], env=env, check=True)
        for name, (url, digest) in SOURCES.items():
            req = Request(url, headers={"User-Agent": "OmicsMatic-Rphenograph"})
            with urlopen(req, timeout=90) as source:
                payload = source.read()
            if hashlib.sha256(payload).hexdigest() != digest:
                raise ValueError(f"Source hash differs for {name}")
            source_file = root / name
            source_file.write_bytes(payload)
            subprocess.run([args.r, "CMD", "INSTALL", "--library=" + str(staged), str(source_file)], env=env, check=True)
        output = subprocess.check_output([args.r, "--vanilla", "--slave", "-e", versions], env=env, text=True)
        if not (staged / "Rphenograph").is_dir() or not (staged / "RANN").is_dir():
            raise ValueError("Missing validated R package after installation")
        (staged / "source-lock.json").write_text(json.dumps(SOURCES, indent=2) + "\n", encoding="utf-8")
        staged.rename(library)
        print(output, end="")


if __name__ == "__main__":
    main()
