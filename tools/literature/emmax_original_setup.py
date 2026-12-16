"""Install original Michigan EMMAX executables in private versioned directories using verified archive members."""
import argparse
import hashlib
import io
from pathlib import Path
import tarfile
import urllib.request

BASE = "https://csg.sph.umich.edu/kang/emmax/download/"
RELEASES = {
    "beta-07Mar2010": ("emmax-beta-07Mar2010.tar.gz","c323e04f93fb5adefb139a0200f4d091c5e05e3bb8cefdb44081b16dbb521032",
                       {"emmax":("emmax-beta-07Mar2010/emmax","6f6313f3ae2f82125fb3fa563d6e1c1947aff1413ce01dba9800292bff9ad04f"),
                        "emmax-kin":("emmax-beta-07Mar2010/emmax-kin","52b62135a0a1662fbda36d0a29bc38da4188f9a312404745260eae4f86b7b96f")}),
    "2012-02-10": ("emmax-intel-binary-20120210.tar.gz","e2a582851ba1be908757d4ef436e98ad76664a0c55e00d13e55fa35fe2ba54dd",
                   {"emmax":("emmax-intel64","ae2a0ffa285b846b785efe68f0cefeb9bcd4b2a288e53e8368fd6ef01dd8a76b"),
                    "emmax-kin":("emmax-kin-intel64","cce230d866ab2a87da224b84d742493584d91ff65614d38fae9c99d31c6b8f9f")}),
}

def sha(data):
    return hashlib.sha256(data).hexdigest()


def install(runtime):
    for edition,(archive,checksum,tools) in RELEASES.items():
        dest=runtime/edition
        dest.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(BASE+archive,timeout=60) as response:
            data=response.read()
        if sha(data)!=checksum:
            raise ValueError("Unverified official archive: "+archive)
        with tarfile.open(fileobj=io.BytesIO(data),mode="r:gz") as source:
            for name,(member,member_digest) in tools.items():
                binary=source.extractfile(member).read()
                if sha(binary)!=member_digest:
                    raise ValueError("Unverified official executable: "+name)
                p=dest/name
                if p.exists() and sha(p.read_bytes())!=member_digest:
                    raise ValueError("Choose a fresh runtime directory; different executable at "+str(p))
                if not p.exists():
                    with p.open("xb") as output:
                        output.write(binary)
                    p.chmod(0o700)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--runtime",type=Path,required=True)
    install(cli.parse_args().runtime.resolve())
