"""Verify P071's primary methods and archive only its original public article and reporting summary."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

XML_SHA = "0706316643483beae85d52dd959c6615e3f3f1ece9778a7d5b712e6126db9772"
BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/"
REPORT = "41586_2025_9799_MOESM2_ESM.pdf"
PUBLIC = {
    "PMC12711557.1.pdf": (
        "P071",
        BASE + "PMC12711557.1.pdf",
        31193191,
        "d33c7bf4c0be4dd338f69b988e825425167c86be195591edb1d478fd28065f16",
    ),
    REPORT: (
        "P071",
        BASE + REPORT,
        3423617,
        "be6598e5d455e83554d0b1c951e5d4faa0459a901a4fe2a1d1b656a166375d58",
    ),
}
TOOLS = {
    "ancibd": (
        "ancIBD",
        r"\bancIBD\b",
        (23, 25),
        "0.5",
        "Identify distant sharing and characterize relatives from imputed ancient genomes. Use total length and counts above 12 cM for close-relative comparisons and above 8 cM for other summaries and karyotypes.",
        "Reporting Summary, page 2; the main methods give no release number.",
    ),
    "read-v2": (
        "READ",
        r"\bREAD(?:\s+v\.2)?\b",
        (23, 25),
        "2",
        "Estimate degrees of kinship from genome-wide pseudo-haploid sharing and distinguish first-degree relationship classes.",
        "The original Methods specify READ v.2. Require the named software context or its associated cited reference when searching for this generic word.",
    ),
    "lcmlkin": (
        "lcMLkin",
        r"\blcMLkin\b",
        (23, 24, 25),
        None,
        "Estimate kinship using genotype likelihoods and probabilities of zero, one or two alleles being identical by descent; compare with expected close-kin classes.",
        "The paper does not report a software release.",
    ),
    "kin": (
        "KIN",
        r"\bKIN\b",
        (23, 25),
        None,
        "Apply a third hidden Markov method to assess within-second-degree relationships among Huangchengtai samples.",
        "The label is case-sensitive and context-specific. The article does not report a release.",
    ),
    "snpbam2vcf": (
        "SNPbam2vcf.py",
        r"\bSNPbam2vcf\.py\b",
        (24,),
        None,
        "Call genotype likelihoods at pruned SNPs for the lcMLkin analysis.",
        "Bundled lcMLkin helper; keep parent-tool attribution.",
    ),
    "plink": (
        "PLINK",
        r"\bPLINK\b",
        (24,),
        "1.90",
        "Prune variants for linkage disequilibrium before genotype-likelihood-based kinship analysis.",
        "The edition comes from the Reporting Summary, page 2.",
    ),
    "glimpse": (
        "GLIMPSE2",
        r"\bGLIMPSE2\b",
        (25,),
        "2",
        "Impute individuals above 0.5× coverage against a 1000 Genomes Phase 3 reference before ancIBD.",
        "The Methods name GLIMPSE2; the Reporting Summary, page 2, lists the same generation.",
    ),
}


def role_source(cache):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from collect_omics_review import paragraphs, words

    xml = gzip.decompress((cache / "PMC12711557.xml.gz").read_bytes())
    if sha256(xml).hexdigest() != XML_SHA:
        raise ValueError("P071 frozen XML changed")
    root = ET.fromstring(xml)
    group = [
        r for r in paragraphs(root) if r["section"] == "Methods / Relatedness analyses"
    ]
    records = {}
    for key, (name, pattern, expected, edition, role, scope) in TOOLS.items():
        anchors = []
        for row in group:
            match = re.search(pattern, row["match_text"])
            if match:
                anchors.append(
                    dict(
                        paragraph_index=row["paragraph_index"],
                        section=row["section"],
                        paragraph_sha256=sha256(row["text"].encode()).hexdigest(),
                        matched_text=match[0],
                    )
                )
        if tuple(a["paragraph_index"] for a in anchors) != expected:
            raise ValueError("P071 role changed: " + name)
        records[key] = dict(
            name=name,
            pattern=pattern,
            version_reported=edition,
            role=role,
            scope=scope,
            named_paragraphs=anchors,
        )
    figures = []
    for fig in root.findall(".//fig"):
        if fig.get("id") not in {"Fig3", "Fig4", "Fig7", "Fig8"}:
            continue
        cap = fig.find("caption")
        figures.append(
            dict(
                xml_id=fig.get("id"),
                label=words(fig.find("label")),
                title=words(cap.find("title")),
                caption_sha256=sha256(words(cap).encode()).hexdigest(),
            )
        )
    if len(figures) != 4:
        raise ValueError("P071 named figure references changed.")
    return dict(
        paper="P071",
        doi="10.1038/s41586-025-09799-x",
        pmcid="PMC12711557",
        xml_sha256=XML_SHA,
        reporting_summary=dict(
            source=BASE + REPORT,
            page=2,
            bytes=PUBLIC[REPORT][2],
            sha256=PUBLIC[REPORT][3],
        ),
        named_methods=records,
        figure_anchors=figures,
        public_input_register="P071-P078-PUBLIC-REFERENCES.json",
        figure_reference_register="P071-FIGURE-REFERENCES.json",
        table_scope="S12 contains pair-level maxima, sums and counts above thresholds. Segment lengths, chromosome endpoints and marker counts are not columns in this table.",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="mode", required=True)
    for name in ("roles", "archive"):
        q = commands.add_parser(name)
        q.add_argument("directory", type=Path)
        q.add_argument("output", type=Path)
    a = p.parse_args()
    if a.mode == "roles":
        record = role_source(a.directory)
    else:
        from study_sources import archive

        outcome = archive(a.directory, PUBLIC)
        record = dict(
            paper="P071", doi="10.1038/s41586-025-09799-x", objects=outcome["objects"]
        )
    value = (json.dumps(record, indent=2, ensure_ascii=False) + "\n").encode()
    if a.output.exists():
        if a.output.read_bytes() != value:
            raise ValueError("Existing evidence differs.")
    else:
        with a.output.open("xb") as f:
            f.write(value)


if __name__ == "__main__":
    main()
