"""Prepare a reusable phased 1000 Genomes GRCh37 EUR reference or pin its files in GCS."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

import requests

BASE = "https://1000genomes.s3.amazonaws.com/release/20130502/"
CHROMOSOME = BASE + "ALL.chr3.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
POPULATION = BASE + "integrated_call_samples_v3.20130502.ALL.panel"
TARGET = "gs://fhs-data/joehanes/omicsmatic/references/ibdseq/P078-grch37-eur503-v1/"
ETAG = "60419c6126479f2a8447d95dbe52939a-9"
ROOT_INPUTS = Path.home() / ".local/share/omicsmatic/study-results/ibis/P078-20261208"

def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()

def prepare(root):
    panel = root / "phase3.panel"
    response = requests.get(POPULATION, timeout=120)
    response.raise_for_status()
    assert hashlib.md5(response.content).hexdigest() == "7ee5675553088230530a7fe88c22f201"
    with panel.open("xb") as output:
        output.write(response.content)
    names = [r.split()[0] for r in panel.read_text().splitlines()[1:] if r.split()[2] == "EUR"]
    assert len(set(names)) == len(names) == 503
    (root / "eur.ids").write_text("\n".join(names) + "\n")
    positions = set()
    for dataset in ("hazelton-gt", "negative-diploid"):
        with (ROOT_INPUTS / (dataset + ".bim")).open() as source:
            for line in source:
                chrom, _, _, bp, _, _ = line.split()
                assert chrom == "3"
                positions.add(int(bp))
    (root / "positions.tsv").write_text("".join(f"3\t{x}\n" for x in sorted(positions)))
    assert len(positions) == 81416
    vcf = root / "eur-matched.vcf.gz"
    if vcf.exists():
        raise FileExistsError(vcf)
    cmd = ["bcftools", "view", "--no-version", "-S", str(root / "eur.ids"), "-T",
           str(root / "positions.tsv"), "--min-alleles", "2", "--max-alleles", "2",
           "-v", "snps", "-Oz", "-o", str(vcf)]
    count = 0
    whole = hashlib.sha256()
    with requests.get(CHROMOSOME, headers={"If-Match": '"' + ETAG + '"'}, stream=True, timeout=180) as remote:
        remote.raise_for_status()
        assert remote.headers["ETag"].strip('"') == ETAG
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as bcftools:
            for block in remote.iter_content(4 << 20):
                bcftools.stdin.write(block)
                count += len(block)
                whole.update(block)
            bcftools.stdin.close()
            assert bcftools.wait() == 0
    assert count == 1105776520
    assert whole.hexdigest() == "31123d852e4dce03bbd16de7cf4168d1c66aa2e7ab4db487e7f6329aa32b7256"
    subprocess.run(["bcftools", "index", "-t", str(vcf)], check=True)
    receipt = dict(source=CHROMOSOME, etag=ETAG, source_bytes=count, source_sha256=whole.hexdigest(),
                   population_source=POPULATION, population_sha256=sha(panel), eur_samples=len(names),
                   sites_requested=len(positions), panel_sha256=sha(vcf), panel_bytes=vcf.stat().st_size)
    with (root / "reference-source.json").open("x") as out:
        json.dump(receipt, out, indent=2)

def retain(root, helper):
    spec = importlib.util.spec_from_file_location("gcs_readback", helper)
    gcs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gcs)
    receipt = json.loads((root / "reference-source.json").read_bytes())
    assert sha(root / "eur-matched.vcf.gz") == receipt["panel_sha256"]
    files = []
    for name, source in (("phase3.panel", POPULATION), ("eur-matched.vcf.gz", CHROMOSOME),
                         ("eur-matched.vcf.gz.tbi", CHROMOSOME)):
        files.append(gcs.pin(gcs.session(), root, TARGET + name, name, source,
                             "1000 Genomes Project, Phase 3, 20130502; EUR subset restricted to P078 chromosome 3 study marker positions."))
    version = subprocess.check_output(["bcftools", "--version"], text=True).splitlines()[:2]
    result = dict(status="PASS", source=receipt, objects=files, bcftools=version,
                  selection="503 EUR samples named in the original population panel; 81,416 chromosome 3 physical positions from public P078 controls. Biallelic SNPs only.",
                  study_input_custody="docs/literature/ibis/STUDY-REFERENCES.json; docs/literature/ancibd/ORIGINAL-PAIR-REFERENCES.json")
    with (root / "publication/STUDY-REFERENCES.json").open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "retain"])
    p.add_argument("root", type=Path)
    p.add_argument("--gcs-helper", type=Path,
                   default=Path(__file__).resolve().parent.parent / "ciri/study_references.py")
    args = p.parse_args()
    if args.mode == "prepare":
        prepare(args.root)
    else:
        retain(args.root, args.gcs_helper)
