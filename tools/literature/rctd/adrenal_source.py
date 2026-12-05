"""Check P117 Visium model choices against the authors' archived Git revision."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

COMMIT = "37c1dd5ff83d04663b8266f0cddba2c45becd445"
PROJECT = "https://gitlab.com/api/v4/projects/70440345/repository/files/"
FILES = {
    "Visium/Samples_overview.Rmd": {
        "four independent sections": "VisSamps <- mclapply(sampaths, basic.Read.Spatial",
        "adult single-cell reference": "AdultAdrenalReferenceCellTypes <- Reference(AdultReference@assays$RNA@counts",
        "reference refactoring": 'AdultReference$Annotation[AdultReference$Annotation == "T/NK cells"] <- "T-NK cells"',
        "integer spatial counts": "vis@assays$Spatial@counts",
        "ten-class model": "create.RCTD(puck, AdultAdrenalReferenceCellTypes, max_cores = 80)",
        "full mode": 'run.RCTD, doublet_mode = "full"',
        "per-spot proportions": "LRR@results$weights <- normalize_weights(LRR@results$weights)",
        "expected expression": "Expected.CMs <- mclapply(RCTDs, Decompose.Visium.CM"
    },
    "Visium/All_cell_types.Rmd": {
        "ten-class fit loaded for downstream analysis": 'readRDS("RDS/AdultAdrenalRCTDsCellTypes.rds")',
        "proportions assigned to spatial metadata": "VisSamps[[sam]][[ct_new]] <- RCTDs[[sam]]@results$weights[cells, ct]",
    },
    "HumanAdult/Ambient_RNA.Rmd": {
        "upstream ambient RNA correction explored": "basic.SoupX.estimation",
        "QC on corrected molecular counts": "nCount_RNAcorrected > 500",
    },
}


def audit():
    records = {}
    for name, expected in FILES.items():
        path = "Adrenal2/" + name
        url = PROJECT + quote(path, safe="") + "/raw?ref=" + COMMIT
        with urlopen(url, timeout=60) as response:
            body = response.read()
        lines = body.decode().splitlines()
        locators = {}
        for role, text in expected.items():
            matches = [n for n, line in enumerate(lines, 1) if text in line]
            if not matches:
                raise ValueError(name + ": missing source evidence for " + role)
            locators[role] = matches
        records[name] = dict(url=url, bytes=len(body), sha256=hashlib.sha256(body).hexdigest(), lines=locators)
    return dict(paper="P117", doi="10.1038/s41588-026-02737-1", author_archive="10.5281/zenodo.20258071",
                author_git_revision=COMMIT, scripts=records,
                qualification="The author scripts record full-mode fitting, subsequent weight normalization and a separate expected-expression calculation. The GEO single-cell counts differ from the processed atlas totals.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = audit()
    if args.write:
        with args.receipt.open("x") as f:
            json.dump(report, f, indent=2)
            f.write("\n")
    elif json.loads(args.receipt.read_bytes()) != report:
        raise SystemExit("The archived source files or analysis roles differ")
