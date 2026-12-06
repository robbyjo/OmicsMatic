"""Restore and verify the author's snpAD tarball using the existing system trust roots."""
import hashlib
import ssl
import subprocess
import tempfile
import urllib.request
from pathlib import Path
from sys import argv

from original_runtime import ARCHIVE_SHA


CA_URL = "https://repo.harica.gr/certs/HARICA-GEANT-TLS-E1.der"
CA_SHA = "6cdf0ba1711e856d228ba00ca04c5c1c3d79944c037b713b155a4ee4b47ec53c"
SOURCE = "https://bioinf.eva.mpg.de/snpAD/snpAD-0.3.11.tar.gz"


def fetch(url, context):
    class SecureRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            if not newurl.lower().startswith("https://"):
                raise ValueError("An HTTPS download attempted to downgrade the connection")
            return super().redirect_request(req, fp, code, msg, headers, newurl)
    op = urllib.request.build_opener(urllib.request.HTTPSHandler(context=context), SecureRedirect())
    with op.open(url, timeout=60) as stream:
        return stream.read()


def restore(path):
    ctx = ssl.create_default_context()
    issuer = fetch(CA_URL, ctx)
    if hashlib.sha256(issuer).hexdigest() != CA_SHA:
        raise ValueError("HARICA issuer certificate differs from the pinned issuer")
    pem = ssl.DER_cert_to_PEM_cert(issuer)
    with tempfile.TemporaryDirectory() as scratch:
        cert = Path(scratch) / "issuer.pem"
        cert.write_text(pem)
        subprocess.run(["openssl","verify","-CApath","/etc/ssl/certs",cert], check=True)
    ctx.load_verify_locations(cadata=pem)
    if hasattr(ssl, "VERIFY_X509_PARTIAL_CHAIN"):
        ctx.verify_flags &= ~ssl.VERIFY_X509_PARTIAL_CHAIN
    data = fetch(SOURCE, ctx)
    if hashlib.sha256(data).hexdigest() != ARCHIVE_SHA:
        raise ValueError("The author's archive differs from the qualified snpAD release")
    with path.open("xb") as out:
        out.write(data)


if __name__ == "__main__":
    restore(Path(argv[1]))
