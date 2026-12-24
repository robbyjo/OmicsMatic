# SPDX-License-Identifier: GPL-3.0-or-later
"""Check exact article versions and method passages for LDSC matrix workflows."""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

# Keys give the expected local XML stem. Paragraph positions are zero-based within body.
ARTICLES = {
    "P035": ("PMC12779569", "10.1038/s41586-025-09820-3",
             "10aa594789c55d0c3a1a2700463dbacaccf945c49458aa0d7d78dca230b257e1",
             37, ("factanal", "promax", "varimax")),
    "P125": ("PMC12695632", "10.1038/s41588-025-02396-8",
             "de3e59462cf22b3d65cc08b2a1a99bc6d4df47a9da9a5849ca84e732ef935aa3",
             29, ("genomic SEM", "LDSC", "eoMDD", "loMDD", "genetic correlations")),
    "P131": ("PMC13553304", "10.1038/s41588-026-02735-3",
             "90e44c85365c5b2fcb01d0ddaeb787fd6080bfe57d7010643fbc8fc6d85199f7",
             38, ("z > 4", "z > 7", "genetic covariance P < 0.05")),
    "P140": ("PMC12695639", "10.1038/s41588-025-02391-z",
             "8c13ed981b47641215038fa34dab2cc3e2aadeccba1e81769249159fe8dfef00",
             69, ("Genomic SEM", "SNP heritability", "dependence between estimates", "p.adjust")),
    "P150": ("PMC11549047", "10.1038/s41588-024-01933-1",
             "4c0034dab25c088fac21ec8e9ce629d76f79665046059e36bd7053bab6777f91",
             58, ("factanal", "three-factor", "Promax")),
}


def study_checks(folder):
    results = []
    for study, (pmc, doi, digest, index, phrases) in ARTICLES.items():
        content = (folder / (study + ".xml")).read_bytes()
        if hashlib.sha256(content).hexdigest() != digest:
            raise ValueError("Restore the exact article version for " + study)
        article = ET.fromstring(content)
        ids = {e.get("pub-id-type"): e.text for e in article.findall(".//article-id")}
        if ids.get("pmcid-ver") != pmc + ".1" or ids.get("doi") != doi:
            raise ValueError("Check article identifiers for " + study)
        text = " ".join("".join(article.findall("./body//p")[index].itertext()).split())
        if not all(x in text for x in phrases):
            raise ValueError("Review the method passage for " + study)
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml"
        results.append(dict(paper_id=study, pmcid=pmc, doi=doi, sha256=digest, url=url,
                            body_paragraph=index, passage_sha256=hashlib.sha256(text.encode()).hexdigest(),
                            checks=phrases, verified=True))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(study_checks(args.source), indent=2))
    except FileNotFoundError as error:
        parser.exit(3, f"SKIP3. Supply the five article XML files. {error}\n")
    except (ValueError, OSError, IndexError, ET.ParseError) as error:
        parser.exit(2, f"FAIL2. Check article versions. {error}\n")
