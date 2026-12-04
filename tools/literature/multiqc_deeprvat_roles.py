"""Rebuild the MultiQC and DeepRVAT study-use records from the frozen primary articles."""
import argparse
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET

from illumina_study_catalog import paragraphs
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
BASE = "018211a856743cfb6569f344743766929dbb5dc2"
SUPPLEMENT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM1_ESM.pdf"
SUPPLEMENT_SHA = "f0fce73b1e31cb7b3d38d60a7467061189258d8ad47cebd8a49e0d5f01326fd0"
ROLES = {
    "multiqc": {
        "P032": ([40], "1.9", "Bulk RNA-sequencing quality reports for primary human T cells",
                 "The authors generated per-sample quality metrics using FastQC 0.11.9, RSeQC 3.0.1 and MultiQC 1.9 in their bulk RNA-seq analysis. The Methods distinguish this quality-control stage from count generation and differential-expression testing.",
                 "The paper does not specify the MultiQC invocation, report filename, selected modules or per-sample quality values."),
        "P050": ([45], None, "Read-quality reporting",
                 "The authors cite FastQC and MultiQC together for assessing raw read quality.",
                 "The named paragraph gives no software version, command or report-level measurements.")
    },
    "deeprvat": {
        "P204": ([53], None, "Discussion of possible future work",
                 "The authors suggested that future allelic-series methods could build on the DeepRVAT seed-gene strategy.",
                 "A prospective discussion mention. The paper does not report executing DeepRVAT as part of this analysis."),
        "P141": ([1, 4, 15, 58], None, "Pretrained gene-impairment scores as a comparator for rare-variant polygenic scores",
                 "The RareEffect study benchmarked DeepRVAT by selecting genes through its discovery pipeline and averaging scores from its 30 pretrained models using 34 annotations. Supplementary Note 2 describes three cholesterol phenotypes. The authors estimated DeepRVAT gene weights in 133,125 UK Biobank 200K participants, and evaluated methods on a common 33,125-person test set.",
                 "The tested phenotypes had been used for DeepRVAT pretraining. The authors report that DNAnexus incompatibility limited DeepRVAT to the earlier local release, whereas other methods trained on 314,198 participants. The main Results refer to five phenotypes overall. Supplementary Note 2 gives the three-cholesterol-phenotype protocol."),
        "P154": ([4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,23,24,25,26,27,30,31,34,35,36,38,40,48,56,58,59,60,62,65,66,69,70], None,
                 "Deep-set learning of gene impairment, association testing and rare-variant augmentation of polygenic scores",
                 "The method developers trained on annotated sets of rare exome variants per person and gene. Their cross-validation used five folds and six models per fold. The ensemble produced gene impairment scores for 307,560 additional UK Biobank participants. They tested scores with SEAK or REGENIE, and separately evaluated whether adding rare-variant scores improved common-variant phenotype predictions.",
                 "The paper reports SEAK 0.4.3 and REGENIE 3.4.1 for distinct testing configurations and identifies the package, pretrained models, analysis code and aggregate results with separate archival DOIs. The neural score generator, downstream tests and prediction assessment are distinct operations.")
    }
}
ARCHIVES = {
    "software": ("12742874", "deeprvat.zip", 233941914, "844b87ecb26eb7061180fbbb86ee9e25"),
    "pretrained_models": ("12772611", "pretrained_models.zip", 1127520, "af11e4a8bc17edf2e2039e2bad6d252e"),
    "analysis_code": ("12742896", "deeprvat-analysis.zip", 5554858, "897cad0dee552b63aa88f517fcbd91cb"),
    "aggregate_results": ("12736824", "UKBB_470k_deeprvat_results.csv", 406580460, "9107d56f64fc533e8805e03d6ea3e51c"),
}


def frozen(name):
    return json.loads(subprocess.check_output(["git","cat-file","blob",BASE + ":" + name],cwd=ROOT))


def read_benchmark(pdf):
    from pypdf import PdfReader
    if pdf:
        data = pdf.read_bytes()
    else:
        with urllib.request.urlopen(SUPPLEMENT, timeout=90) as source:
            data = source.read()
    require(len(data) == 14_467_930 and hashlib.sha256(data).hexdigest() == SUPPLEMENT_SHA, "Original supplement mismatch")
    page = PdfReader(BytesIO(data)).pages[3].extract_text()
    text = " ".join(page.split())
    for token in ("three cholesterol phenotypes", "30 models", "34 annotations", "pretrain", "133,125", "314,198", "33,125", "DNAnexus"):
        require(token in text, "Original P141 comparison evidence changed: " + token)
    return dict(source_url=SUPPLEMENT, pdf_sha256=SUPPLEMENT_SHA, pdf_page=4, section="Supplementary Note 2",
                participants=dict(DeepRVAT_training=133125, other_methods_training=314198, shared_test=33125),
                models=30, annotations=34, tested_phenotypes_used_in_pretraining=True,
                retained_reference="docs/literature/deeprvat/P141-REFERENCE-GCS.json")


def records(cache, pdf):
    papers = frozen("docs/literature/omics-2023-2026/papers.json")
    definitions = frozen("docs/literature/infercnv/COMPANION-REGISTRY.json")
    patterns = {t["id"]:re.compile(t["pattern"], re.I) for t in definitions if t["id"] in ROLES}
    result = {tid:{} for tid in ROLES}
    require(len(papers) == 250 and patterns.keys() == ROLES.keys(), "Cohort or tool population changed")
    for paper in papers:
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Full-text digest mismatch")
        root = ET.fromstring(raw)
        rows = list(paragraphs(root))
        for tid, pattern in patterns.items():
            anchors = []
            for row in rows:
                hit = pattern.search(row["match_text"])
                if hit:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=hit[0]))
            if not anchors:
                continue
            pid = paper["paper_id"]
            require(pid in ROLES[tid], "Unreviewed named context in " + pid)
            indexes, version, role, summary, scope = ROLES[tid][pid]
            require(indexes == [r["paragraph_index"] for r in anchors], "Named context mismatch in " + pid)
            record = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"], role=role,
                          version_reported=version, use_summary=summary, scope=scope, named_paragraphs=anchors,
                          review_disposition="direct")
            if pid == "P204":
                record["review_disposition"] = "prospective discussion only; excluded from paper-tool observations"
            if pid == "P141":
                record["supplementary_benchmark"] = read_benchmark(pdf)
            if pid == "P154":
                citation_text = " ".join("".join(r.itertext()) for r in root.iter("ref"))
                sources = {}
                for key,(rid,name,size,md5) in ARCHIVES.items():
                    doi = "10.5281/zenodo." + rid
                    require(doi in citation_text, "Missing author software or data DOI " + doi)
                    sources[key] = dict(doi=doi, original_file=name, provider_metadata_bytes=size, provider_md5=md5)
                record["author_archives"] = sources
            result[tid][pid] = record
    require(all(r.keys() == ROLES[tid].keys() for tid,r in result.items()), "Missing study")
    return {tid:dict(checked_papers=len(papers), roles={tid:r}) for tid,r in result.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--p141-supplement", type=Path, help="Original paper supplement. Otherwise read the public original in memory.")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for tid,result in records(args.xml_cache,args.p141_supplement).items():
        path = ROOT/"docs/literature"/tid/"SOURCE-ROLES.json"
        if args.write:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8",newline="\n")
        else:
            require(json.loads(path.read_bytes()) == result, "Retained source record changed for " + tid)
    print("Verified both MultiQC uses and both DeepRVAT uses against the 250-paper cohort and P141 benchmark supplement.")
