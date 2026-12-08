"""Archive measured native plots and inputs and verify every restored byte."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(chunk)
    return h.hexdigest()


def sha(path):
    with path.open("rb") as f:
        return digest(f)


def retain(checked, study, reference):
    report = json.loads((checked / "NATIVE-XY-COMPARISON.json").read_text())
    assert report["status"] == "PASS"
    files = {}
    for name, profile in report["profiles"].items():
        for product, expected in profile["native_products"].items():
            path = checked / name / product
            assert checked in path.resolve().parents and path.is_file() and not path.is_symlink()
            if path.suffix in {".tsv", ".png"}:
                assert sha(path) == expected
                files[f"profiles/{name}/{product}"] = path
    for name, path in {
        "P009-composition": study / "P009/P009-composition.tsv",
        "P014-PCA": study / "P014/P014-pca.tsv",
        "penguin-regression": reference / "penguins.tsv",
        "pasilla-quantiles": reference / "pasilla-quantiles.tsv",
    }.items():
        assert sha(path) == report["profiles"][name]["source_sha256"]
        files["inputs/" + path.name] = path
    digests = {name: sha(path) for name, path in sorted(files.items())}
    vault = Path.home() / ".local/share/omicsmatic/seaborn/native-xy"
    vault.mkdir(parents=True, mode=0o700, exist_ok=True)
    archive = vault / ("measured-plots-" + report["jar_sha256"][:16] + ".tar.gz")
    if not archive.exists():
        temp = archive.with_suffix(f".{os.getpid()}.partial")
        try:
            with tarfile.open(temp, "x:gz") as bundle:
                for name in digests:
                    bundle.add(files[name], arcname=name, recursive=False)
            temp.chmod(0o600)
            os.link(temp, archive)
        finally:
            temp.unlink(missing_ok=True)
    with tarfile.open(archive, "r:gz") as bundle:
        assert bundle.getnames() == list(digests)
        for member in bundle:
            assert member.isfile()
            with bundle.extractfile(member) as src:
                assert digest(src) == digests[member.name]
    receipt = dict(status="PASS", jar_sha256=report["jar_sha256"],
                   private_archive="$HOME/" + str(archive.relative_to(Path.home())),
                   bytes=archive.stat().st_size, sha256=sha(archive), members=len(digests),
                   member_bytes=sum(p.stat().st_size for p in files.values()),
                   all_members_reread=True, contents="Measured inputs, native plots and numerical tables. Restore using tar on the authorized Linux host.")
    (checked / "NATIVE-XY-RETENTION.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    retain(*(Path(arg).resolve() for arg in sys.argv[1:]))
