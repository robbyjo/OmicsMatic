"""Retrieve the two human studies' public structural references and pin complete original GCS objects."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from urllib.request import Request, urlopen

APOB = "ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein"
APOB_REV = "9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391"
JAG1 = "tris-10/JAG1-Membrane-Expression-Assay"
JAG1_REV = "f7d75684b291b0619ed77d46099f04511c374914"
TABLES = ["all_xlinks_large", "all_xlinks_small", "all_common_xlinks_small_and_large",
          "unique_xlinks_large", "unique_xlinks_small"]


def sources():
    data = {}
    for name in ("5UK5", "4CBZ", "9E9R", "9EA7", "9EAG"):
        for ext in (("pdb", "cif") if name in ("5UK5", "4CBZ") else ("cif",)):
            data[f"{name}.{ext}"] = f"https://files.rcsb.org/download/{name}.{ext}"
    for key in ("P04114", "P78504", "Q04721"):
        data[key + ".fasta"] = f"https://rest.uniprot.org/uniprotkb/{key}.fasta"
    for tag, pmc, supplements in [
            ("P232", "PMC11339624", ["mmc1.pdf"]),
            ("P028", "PMC11839476", ["41586_2024_8467_MOESM1_ESM.pdf"])]:
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/"
        data[tag + ".pdf"] = url + pmc + ".1.pdf"
        for name in supplements:
            data[tag + "-supplement.pdf"] = url + name
    for tag, repo, commit in [("P232", JAG1, JAG1_REV), ("P028", APOB, APOB_REV)]:
        data[tag + "-tree.json"] = f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"
        data[tag + "-README.md"] = f"https://raw.githubusercontent.com/{repo}/{commit}/README.md"
    for f in ["python/xlink_analysis_functions.py", "python/xlink_analysis_script.py", "LICENSE",
              *["data/" + n + ".csv" for n in TABLES]]:
        data[f.rsplit("/", 1)[-1]] = f"https://raw.githubusercontent.com/{APOB}/{APOB_REV}/{f}"
    return data


def obtain(directory):
    directory.mkdir(parents=True, exist_ok=True)
    def fetch(entry):
        name, url = entry
        out = directory / name
        if not out.exists():
            tmp = out.with_name(name + ".part")
            with urlopen(Request(url, headers={"User-Agent": "OmicsMatic-study-validation"}), timeout=150) as stream, tmp.open("wb") as dest:
                shutil.copyfileobj(stream, dest)
            tmp.replace(out)
        with out.open("rb") as stream:
            sha = hashlib.file_digest(stream, "sha256").hexdigest()
        return dict(name=name,source_url=url,bytes=out.stat().st_size,sha256=sha)
    with ThreadPoolExecutor(6) as pool:
        return list(pool.map(fetch, sources().items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--mirror", action="store_true")
    ap.add_argument("--bucket", default="fhs-data")
    ap.add_argument("--prefix", default="joehanes/omicsmatic/references/colabfold/human-studies-v1/")
    args = ap.parse_args()
    rows = obtain(args.directory)
    if args.mirror:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"washu"))
        from study_lock import mirror
        rows = mirror(args.directory, rows, args.bucket, args.prefix)
        assert all(r["full_generation_readback_verified"] for r in rows)
    args.out.write_text(json.dumps(dict(objects=len(rows), bytes=sum(r["bytes"] for r in rows), references=rows), indent=2) + "\n")
