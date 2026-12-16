"""Capture or replay the two public GEPIA2 responses consumed by gepia 0.3."""
import hashlib
import io
import json
import os
from pathlib import Path
import re
import socket
import sys
from urllib import error, request
from urllib.parse import urlsplit

MODULE_SHA = "2602b230aeb79345019812a9cf19158f15ed61e14069fcc7c747ef109b1aae3f"
BASES = {"stock": "http://118.190.148.166/GEPIA2/", "published": "http://gepia2.cancer-pku.cn/"}
JSON_NAME = "service-response.json"
PLOT_NAME = "correlation.pdf"
SOURCE_NAME = "source.json"
TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
PDF_NAME = re.compile(r"[A-Za-z0-9_.,+%()-][A-Za-z0-9_.,+%()-]*\.pdf")


class Unavailable(Exception):
    pass


def sha(data):
    return hashlib.sha256(data).hexdigest()


def client(options):
    if "python-library" in options:
        sys.path.insert(0, options["python-library"])
    try:
        import gepia
    except ImportError as exc:
        raise Unavailable("Install the official gepia 0.3 module and set --python-library") from exc
    if sha(Path(gepia.__file__).read_bytes()) != MODULE_SHA:
        raise Unavailable("Restore the unmodified gepia.py from the 0.3 PyPI source distribution")
    return gepia


def tokens(options, key):
    values = options[key].split(",")
    if len(values) != len(set(values)) or any(not TOKEN.fullmatch(v) for v in values):
        raise ValueError("Supply distinct comma-separated identifiers in --" + key)
    return values


def make_params(options, gepia):
    datasets = tokens(options, "datasets")
    official = set(gepia.TCGATumor + gepia.TCGANormal + gepia.GTEx)
    unknown = set(datasets) - official
    if unknown:
        raise ValueError("Unknown gepia 0.3 dataset(s): " + ", ".join(sorted(unknown)))
    method = options.get("method", "pearson")
    if method not in ("pearson", "spearman", "kendall"):
        raise ValueError("Supply pearson, spearman or kendall for --method")
    def normalizer(key):
        value = options.get(key, "")
        if value and not TOKEN.fullmatch(value):
            raise ValueError("Supply a single gene identifier for --" + key)
        return value
    return dict(dataset=datasets, methodoption=method, signature1=tokens(options, "genes-x"),
                signature1_norm=normalizer("normalize-x"), signature2=tokens(options, "genes-y"),
                signature2_norm=normalizer("normalize-y"))


def checked_pdf(data):
    if not data.startswith(b"%PDF-") or b"%%EOF" not in data[-1024:]:
        raise ValueError("The returned artifact is not a complete PDF")
    return data


def fetch(opener, url, limit, timeout):
    try:
        with opener(url, timeout=timeout) as response:
            if urlsplit(response.geturl()).netloc != urlsplit(url).netloc:
                raise Unavailable("GEPIA2 redirected away from the selected official endpoint; check service availability")
            data = response.read(limit + 1)
    except (error.URLError, TimeoutError, OSError) as exc:
        raise Unavailable("GEPIA2 request unavailable: " + str(exc) + ". Retry later, use --endpoint published, or replay a captured response") from exc
    if len(data) > limit:
        raise ValueError("A GEPIA2 response exceeds the supported size")
    return data


def execute(options, target):
    gepia = client(options)
    endpoint = options.get("endpoint", "stock")
    if endpoint not in BASES:
        raise ValueError("--endpoint must be stock or published")
    base = BASES[endpoint]
    params = make_params(options, gepia)
    prior = Path(options["replay"]) if options.get("replay") else None
    prior_metadata = None
    if prior:
        if not all((prior / name).is_file() for name in (SOURCE_NAME, JSON_NAME, PLOT_NAME)):
            raise Unavailable("Restore the complete correlate-original directory for --replay")
        prior_metadata = json.loads((prior / SOURCE_NAME).read_bytes())
        if (prior_metadata.get("client_module_sha256") != MODULE_SHA or
                prior_metadata.get("parameters") != params or prior_metadata.get("endpoint") != base):
            raise ValueError("Requested parameters, endpoint or client differ from the captured GEPIA2 result")
    opened, retrieved = request.urlopen, request.urlretrieve
    old_base = gepia.GEPIA
    state = {}
    timeout = int(options.get("request-timeout", 30))
    def serve(url):
        if "request_url" in state or not url.startswith(base + "assets/PHP4/GET_correlation_zf.php?"):
            raise ValueError("Unexpected original GEPIA2 request")
        state["request_url"] = url
        if prior_metadata:
            if prior_metadata["request_url"] != url:
                raise ValueError("The genuine generated request differs from the saved request")
            raw = (prior / JSON_NAME).read_bytes()
            if sha(raw) != prior_metadata["response_sha256"]:
                raise ValueError("Saved GEPIA2 response checksum mismatch")
        else:
            raw = fetch(opened, url, 1024*1024, timeout)
        (target / JSON_NAME).write_bytes(raw)
        try:
            response = json.loads(raw)
        except (ValueError, UnicodeDecodeError) as exc:
            raise Unavailable("GEPIA2 returned a non-JSON service response. Retry later or use --replay") from exc
        if not isinstance(response, dict) or "status" not in response:
            raise Unavailable("GEPIA2 returned an incomplete service response. Check the endpoint or retry later")
        if response["status"] != 0:
            raise Unavailable("GEPIA2 declined the correlation (status " + repr(response["status"]) + "). Check gene identifiers and dataset; retry after any rate limit")
        name = response.get("outdir")
        if not isinstance(name, str) or not PDF_NAME.fullmatch(name) or len(name) > 250:
            raise ValueError("GEPIA2 returned an invalid plot filename")
        state.update(plot_name=name, response_sha256=sha(raw))
        return io.BytesIO(raw)
    def retrieve(url, filename):
        name = state.get("plot_name")
        path = Path(filename)
        if (not name or url != base + "tmp/" + name or path != target / name or "plot_sha256" in state):
            raise ValueError("Unexpected GEPIA2 plot URL or path")
        if prior_metadata:
            data = (prior / PLOT_NAME).read_bytes()
            if sha(data) != prior_metadata["plot_sha256"] or url != prior_metadata["plot_url"]:
                raise ValueError("Saved GEPIA2 figure or plot URL checksum mismatch")
        else:
            data = fetch(opened, url, 32*1024*1024, timeout)
        path.write_bytes(checked_pdf(data))
        state.update(plot_sha256=sha(data), plot_bytes=len(data), plot_url=url)
        return str(path), None
    try:
        gepia.GEPIA = base
        request.urlopen, request.urlretrieve = serve, retrieve
        query = gepia.correlation()
        query.setParams(params)
        query.setOutDir(str(target) + os.sep)
        output = query.query()
        if output is None or "plot_sha256" not in state or Path(output) != target / state["plot_name"]:
            raise Unavailable("The original client returned no verified plot. Check genes, datasets and GEPIA2 service status")
        Path(output).replace(target / PLOT_NAME)
    finally:
        gepia.GEPIA = old_base
        request.urlopen, request.urlretrieve = opened, retrieved
    state.update(client="gepia", version="0.3", client_module_sha256=MODULE_SHA, endpoint=base,
                 mode="replay" if prior else "live", parameters=params)
    (target / SOURCE_NAME).write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    return state


def main():
    path = Path(sys.argv[1]).resolve()
    try:
        execute(json.loads(path.read_bytes()), path.parent)
        print("WARNING. The server returns a correlation figure with rounded labels. Individual expression values and full-precision statistics are not supplied.")
        return 0
    except Unavailable as exc:
        print("SKIP3. " + str(exc))
        return 3
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print("FAIL2. " + str(exc))
        return 2


if __name__ == "__main__":
    sys.exit(main())
