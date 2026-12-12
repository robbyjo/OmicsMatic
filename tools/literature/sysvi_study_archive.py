"""Preserve actual P062 fitted inputs, outputs and history with verified full member readback."""
import argparse
import hashlib
import json
import os
import zipfile
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", required=True, type=Path)
    p.add_argument("--private", required=True, type=Path)
    args = p.parse_args()
    root = args.stage.resolve(strict=True)
    private = args.private.resolve()
    if private.is_relative_to(root):
        raise ValueError("Private recovery directory must live outside the temporary study stage")
    private.mkdir(parents=True, exist_ok=True, mode=0o700)
    name = "P062-sysvi-six-mouse-integration.zip"
    receipt = private / "P062-ARCHIVE.json"
    archive = private / name
    report = json.loads((root / "aggregate.json").read_bytes())
    cases = ["all100", "glut5", "glut30"]
    if set(report["cases"]) != set(cases):
        raise ValueError("The comparison must qualify all three study runs")
    members = ["prepared/preparation.json", "aggregate.json", "sources.json", "restored.json"]
    for scope in ["all-types", "glutamatergic"]:
        members.extend(f"prepared/{scope}-{cohort}.h5ad" for cohort in ["all", "train"])
    for case in cases:
        direct = f"direct-runs/{case}/fit/"
        packaged = f"packaged-runs/{case}/"
        members.extend(direct + x for x in ["history.tsv", "direct.json", "train-mean.npy", "full-mean.npy", "model/model.pt"])
        for folder in ["fit", "embedded"]:
            members.extend(packaged + folder + "/" + fname for fname in ["latent.tsv", "run.json", "analysis-status.json", "manifest.yaml"])
        members.extend(packaged + "encoded/" + x for x in ["latent.tsv", "analysis-status.json", "manifest.yaml"])
        members.extend(packaged + "fit/" + x for x in ["history.tsv", "encoder.h5", "model/model.pt",
                                                         "model/features.tsv", "model/sysvi.json"])
    for recipe in ["prepare", "run", "direct", "compare"]:
        members.append(f"sysvi_study_{recipe}.py")
    inventory = {}
    with zipfile.ZipFile(archive, "x", allowZip64=True) as z:
        os.chmod(archive, 0o600)
        for member in sorted(members):
            path = root / member
            if path.is_symlink() or not path.resolve(strict=True).is_relative_to(root) or not path.is_file():
                raise ValueError(f"Unexpected archive member {member}")
            inventory[member] = {"bytes": path.stat().st_size, "sha256": digest(path)}
            compression = zipfile.ZIP_STORED if path.suffix in [".h5ad", ".pt"] else zipfile.ZIP_DEFLATED
            z.write(path, member, compress_type=compression, compresslevel=1 if compression else None)
    with zipfile.ZipFile(archive) as z:
        if set(z.namelist()) != set(members) or len(z.namelist()) != len(members):
            raise ValueError("Archive member roster mismatch")
        for member, expected in inventory.items():
            if z.getinfo(member).file_size != expected["bytes"]:
                raise ValueError(f"Archived size differs for {member}")
            with z.open(member) as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != expected["sha256"]:
                    raise ValueError(f"Archived bytes differ for {member}")
    complete = dict(archive=name, bytes=archive.stat().st_size, sha256=digest(archive),
                    jar_sha256=report["jar_sha256"], members=inventory,
                    members_read_back=len(inventory), full_member_readback=True,
                    storage="Protected scientific results on the authorized Linux research host")
    with receipt.open("x", encoding="utf-8") as f:
        json.dump(complete, f, indent=2)
        f.write("\n")
    print(json.dumps({k:v for k,v in complete.items() if k != "members"}))


if __name__ == "__main__":
    main()
