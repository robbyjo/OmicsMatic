"""Resolve AutoComplete and SoftImpute mentions against the 250 frozen article XML files."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

BASE = "c86f78e0a8721becc4efb699e46d7ebb19e345b1"
PATTERNS = {"autocomplete": r"(?<!\w)AutoComplete(?!\w)", "softimpute": r"(?<!\w)soft[- ]?impute(?!\w)"}
ROLES = {
    "autocomplete": {
        "P115": (40, "LifetimeMDD phenotype imputation", "executed",
                 "Used the nonlinear autoencoder to impute LifetimeMDD, tuned hyperparameters on realistic held-out data and compared GWAS using observed, imputed-only and combined phenotypes.",
                 "Training and held-out imputation are supported. The individual-level depression phenome and its GWAS were not rerun."),
        "P118": (5, "Copy-masked autoencoder and multiple imputation", "executed",
                 "Developed AutoComplete for continuous and binary phenotypes. Trained on resampled participants for ten imputations, ran associations separately, then pooled the estimates with Rubin’s rules.",
                 "The public simulated phenotype tutorial and ten independent bootstrap draws are qualified. The UK Biobank fits, GWAS and hyperparameter search were not reproduced."),
        "P147": (80, "Discussion of nonlinear phenotype imputation", "discussion only",
                 "Described AutoComplete as a nonlinear imputation approach. The study selected SoftImpute for its empirical comparison with LTPI.",
                 "The paper supplies no AutoComplete execution or tuning parameters.")
    },
    "softimpute": {
        "P115": (39, "Low-rank depression phenotype imputation", "executed",
                 "Fit the alternating least-squares method on 217 depression-related phenotypes, selected the nuclear-norm penalty by cross-validation and used the latent factors and imputed LifetimeMDD in downstream analyses.",
                 "The ALS fit, missingness-pattern validation and latent factors require separate comparisons."),
        "P118": (40, "Linear imputation comparator", "executed",
                 "Compared SoftImpute with the nonlinear autoencoder for missing phenotypes. Used fivefold cross-validation to tune the nuclear-norm penalty.",
                 "The comparator and its fivefold tuning profile remain pending."),
        "P147": (95, "Imputation comparator in the LTPI study", "executed",
                 "Imputed missing targets using nontarget phenotypes. Selected lambda by tenfold cross-validation using mean squared error between imputed and observed values.",
                 "The SoftImpute fit and tenfold parameter selection remain pending.")
    }
}


def collect(cache):
    folder = ROOT / "docs/literature/omics-2023-2026"
    papers = json.loads((folder / "papers.json").read_bytes())
    verify_fixed_cohort(ROOT, folder, papers)
    output = {key: {} for key in ROLES}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == p["xml_sha256"]
        paras = paragraphs(ET.fromstring(raw))
        for key, pattern in PATTERNS.items():
            found = []
            for para in paras:
                hit = re.search(pattern, para["match_text"], re.I)
                if hit:
                    found.append(dict(section=para["section"], paragraph_index=para["paragraph_index"], matched_text=hit.group(),
                                      paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest()))
            pid = p["paper_id"]
            assert bool(found) == (pid in ROLES[key]), (pid, key)
            if not found:
                continue
            idx, role, attribution, use, scope = ROLES[key][pid]
            primary = next(a for a in found if a["paragraph_index"] == idx)
            output[key][pid] = dict(role=role, attribution=attribution, use_summary=use, scope=scope, primary=primary,
                                    paragraphs=found, doi=p["doi"], pmcid=p["pmcid"], xml_sha256=p["xml_sha256"])
    return {k: dict(checked_papers=len(papers), named_papers=len(v), named_paragraphs=sum(len(r["paragraphs"]) for r in v.values()), papers=v)
            for k,v in output.items()}
