"""Restore the original MAPS mm10 example in full from Git-verified released files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import time
from urllib.request import Request, urlopen

OFFICIAL = ("HuMingLab/MAPS", "0dfac91b74f465f49b130ef3007de1857d62ba66")
EXAMPLE = ("ijuric/MAPS", "21222de72b30457365af378a84e27a9b05f86e36")
RUN = "examples/outputs/test_set1/{}/test_set1_20230507_223000/"
CHROMS = ["chr" + str(i) for i in range(1,20)] + ["chrX"]
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/maps/ijuric-21222de7-mm10-10kb/"


def sources():
    for f in ("MAPS.py", "MAPS_regression_and_peak_caller.r", "MAPS_peak_formatting.r"):
        yield OFFICIAL, "bin/MAPS/" + f, "source/" + f
    yield OFFICIAL, "LICENSE", "source/LICENSE"
    yield EXAMPLE, "bin/MAPS/MAPS_regression_and_peak_caller.r", "source/ijuric-caller.r"
    yield EXAMPLE, "examples/expected_output_test_set1.bedpe", "historical/expected_output_test_set1.bedpe"
    yield EXAMPLE, "examples/test_set1/macs2_peaks_final.replicated.narrowPeak", "input/peaks.narrowPeak"
    yield EXAMPLE, "MAPS_data_files/mm10/genomic_features/F_GC_M_MboI_10Kb_el.mm10.txt", "input/features.tsv"
    for chrom in CHROMS:
        for suffix in ("long.intra.bedpe", "shrt.vip.bed"):
            f = f"test_set1.{chrom}.{suffix}"
            yield EXAMPLE, RUN.format("feather_output") + f, "input/contacts/" + f
        for clas in ("and", "xor"):
            f = f"reg_raw.{chrom}.test_set1.10k.{clas}"
            for suffix in ("", ".MAPS2_pospoisson"):
                yield EXAMPLE, RUN.format("MAPS_output") + f + suffix, "published/" + f + suffix
    for f in ("maps_test_set1.maps", "summary.test_set1.10k.txt", "test_set1.10k.2.peaks",
              "test_set1.10k.2.sig3Dinteractions.bedpe", "test_set1.maps.qc"):
        yield EXAMPLE, RUN.format("MAPS_output") + f, "published/" + f


def fetch(url):
    for attempt in range(5):
        try:
            with urlopen(Request(url, headers={"User-Agent": "OmicsMatic-MAPS-reproduction"}), timeout=120) as src:
                return src.read()
        except OSError:
            if attempt == 4:
                raise
            time.sleep(2**attempt)


def obtain(root):
    trees = {}
    for repo, commit in (OFFICIAL, EXAMPLE):
        tree = json.loads(fetch(f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"))
        if tree["truncated"] or tree["sha"] != commit:
            raise ValueError("Incomplete Git tree: " + repo)
        trees[repo] = {r["path"]:r for r in tree["tree"] if r["type"] == "blob"}

    def get(spec):
        (repo, commit), original, name = spec
        row = trees[repo][original]
        url = f"https://raw.githubusercontent.com/{repo}/{commit}/{original}"
        dest = root / name
        data = dest.read_bytes() if dest.exists() else fetch(url)
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if blob != row["sha"] or len(data) != row["size"]:
            raise ValueError("Expected source Git blob differs: " + name)
        dest.parent.mkdir(exist_ok=True, parents=True)
        if not dest.exists():
            with dest.open("xb") as out:
                out.write(data)
        return dict(path=name, source=url, bytes=len(data), git_blob_sha1=blob, sha256=hashlib.sha256(data).hexdigest())

    with ThreadPoolExecutor(max_workers=6) as ex:
        return list(ex.map(get, sources()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mirror", action="store_true")
    args = parser.parse_args()
    rows = obtain(args.refs)
    out = dict(status="PASS", source_files=rows, source_file_count=len(rows), reference_scope="Complete, unmodified original source, contact inputs and author-generated expected outputs for the 20230507_223000 example; excludes generated validation results.")
    if args.mirror:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        with tempfile.TemporaryDirectory(dir=args.refs) as d:
            p = Path(d) / "original-test-set1.tar"
            with tarfile.open(p, "w", format=tarfile.USTAR_FORMAT) as tar:
                for row in rows:
                    info = tarfile.TarInfo(row["path"])
                    info.size = row["bytes"]
                    info.mode = 0o644
                    with (args.refs / row["path"]).open("rb") as f:
                        tar.addfile(info, f)
            obj = dict(name=p.name, bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            out["objects"] = [mirror_original(p, p.name, obj, PREFIX)]
    with args.out.open("x") as f:
        json.dump(out, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
