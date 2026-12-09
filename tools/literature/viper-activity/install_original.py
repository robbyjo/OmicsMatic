"""Install the unmodified historical GPL 1.6.1 R release in a new private library."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

ROOT = "https://cran.r-project.org/src/contrib/Archive"
PACKAGES = [
    ("segmented_1.6-4.tar.gz", ROOT+"/segmented/segmented_1.6-4.tar.gz",
     "472c08ae3eb1c4e784aba45f3e745b0e946bef77c26fbb9f103fd35e1a349191"),
    ("mixtools_1.0.4.tar.gz", ROOT+"/mixtools/mixtools_1.0.4.tar.gz",
     "62f4b0a17ce520c4f8ed50ab44f120e459143b461a9e420cd39056ee4fc8798c"),
    ("viper_1.6.1.tar.gz", "https://codeload.github.com/bioc/viper/tar.gz/c7b6b9ce68691f934fcfcef1a33fba4253263cc8",
     "194eb0f01cc2153eeb7f994d1aedc27b5ce5ad6b448bb6938a603fae4e3fd85f")]


def install(destination):
    destination = destination.resolve()
    if destination.exists():
        raise FileExistsError("Choose a new R library directory")
    check = ("p<-c('Biobase','e1071','KernSmooth','boot','MASS','nlme');"
             "m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];"
             "if(length(m))stop('Install the prerequisite R packages: ',paste(m,collapse=', '))")
    subprocess.run(["Rscript","--vanilla","-e",check],check=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp)
        lib = stage/"library"
        lib.mkdir()
        env = dict(os.environ, R_LIBS_USER=str(lib))
        for filename,url,digest in PACKAGES:
            with urllib.request.urlopen(url, timeout=90) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Unexpected historical source bytes: "+filename)
            path = stage/filename
            path.write_bytes(data)
            subprocess.run(["R","CMD","INSTALL","-l",str(lib),str(path)],env=env,check=True)
        subprocess.run(["Rscript","--vanilla","-e",
                        "stopifnot(as.character(packageVersion('viper'))=='1.6.1');"
                        "stopifnot(all(c('rowTtest','aREA','viper') %in% getNamespaceExports('viper')))"],
                       env=env,check=True)
        lib.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library",type=Path)
    install(parser.parse_args().library)
