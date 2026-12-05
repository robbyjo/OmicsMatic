"""Audit P141/P154 component methods and distinguish named software from study-type and format matches."""
import argparse
import gzip
import hashlib
import io
import json
import logging
import re
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from collect_omics_review import list_item_paragraphs, paragraphs
from study_references import FILES, P154


# Every index is in the project's frozen JATS section-paragraph coordinate system.
# Supplement-only methods are associated with a relevant paragraph and their separate supplementary anchor.
ROLES = {
    "P141": [
        ("RareEffect", None, "direct", [54,55,58], "Fitted rare-variant effects and built gene-weighted prediction scores."),
        ("SAIGE", None, "direct", [36], "Fitted the null mixed model using the SAIGE step 1 approach; the Reporting Summary lists SAIGE."),
        ("SAIGE-GENE+", None, "direct", [55], "Selected genes by association P values for the rare-variant scores."),
        ("SKAT-O", None, "provider statistic", [11,58], "Used SAIGE-GENE+ Cauchy-combined SKAT-O P values for gene selection in the comparison reported in Supplementary Note 2."),
        ("FaST-LMM", None, "implemented algorithm", [37,39,40], "Applied its variance-component algorithm in RareEffect; a standalone FaST-LMM package invocation is unspecified."),
        ("PRS-CS", None, "direct", [55], "Computed common-variant weights for polygenic scores."),
        ("SBayesRC", None, "direct", [55], "Computed common-variant weights, including the SBayesRC baseline in Supplementary Table 5."),
        ("DeepRVAT", None, "direct", [58], "Computed gene impairment scores using 30 pretrained models, then estimated gene weights for a PRS."),
        ("AlphaMissense", None, "annotation input", [58], "Used existing annotation scores to weight rare variants in gene burdens."),
        ("PrimateAI-3D", None, "annotation input", [58], "Used existing annotation scores to weight rare variants in gene burdens."),
        ("LOFTEE", None, "direct", [59], "Generated gene groups with the LoF transcript effect estimator. High-confidence LoF calls defined the LoF class; low-confidence calls entered the missense class."),
        ("PheWAS R package", None, "direct", [60], "Mapped ICD-10 diagnoses to phecodes for binary phenotype definitions."),
    ],
    "P154": [
        ("DeepRVAT","1.0","direct",[30,59],"Trained multiphenotype models and used the ensemble to compute individual gene impairment scores."),
        ("PyTorch","1.13.1","direct",[36],"Implemented the neural models used for training."),
        ("PyTorch-Lightning","1.5.10","direct",[36],"Provided the training framework for those neural models."),
        ("Python","3.8","analysis environment",[36,74],"The Reporting Summary identifies Python 3.8 as an analysis language."),
        ("bgen","1.6.1","direct",[38],"Wrote per-gene scores as BGEN pseudovariants with probabilities yielding a dosage of twice the impairment score."),
        ("SEAK","0.4.3","direct",[39,41,60,62],"Ran burden and kernel tests and DeepRVAT association tests; conditional models included independent nearby variants."),
        ("SKAT",None,"implemented test",[39,42],"Computed the SKAT statistic via SEAK and, in the separate benchmark, REGENIE."),
        ("Monti et al. kernel test",None,"implemented comparator",[41],"The authors ran an annotation-weighted kernel comparator using SEAK."),
        ("STAAR","0.9.6","direct",[40],"Applied the STAAR software to five variant groups using PHRED-scaled annotations."),
        ("REGENIE","3.4.1","direct",[42,60,62],"Ran gene-level association tests on pseudovariants and the benchmark burden/SKAT analyses. The Reporting Summary abbreviates this release as 3.4."),
        ("BCFtools","1.10.2","direct",[46],"Applied quality filters during UK Biobank exome preprocessing."),
        ("SAMtools","1.9","direct; supplement",[46],"The Reporting Summary identifies SAMtools in the custom exome preprocessing pipeline. Its exact subcommand is unspecified."),
        ("HDF5","1.10.6","file format",[47],"Stored the custom sparse genotype representation. The text does not identify an HDF5 reader or writer library."),
        ("GENCODE","38","reference data",[49],"Assigned variants within 300 base pairs of exons in selected protein-coding Ensembl/HAVANA genes."),
        ("gnomAD","3.0","reference data",[51],"Used population allele frequencies together with UK Biobank frequencies."),
        ("Ensembl VEP","109","direct",[39,50],"Obtained variant consequence and functional annotation data via VEP. Source and edition are identified in Table S3 and the Reporting Summary."),
        ("DeepSEA",None,"model run",[52],"Obtained 919 predictions by running the DeepSEA model through kipoi-veff2, then retained six principal components."),
        ("kipoi-veff2",None,"direct; supplement",[52],"Ran the DeepSEA variant-effect prediction; the Reporting Summary and Table S3 rows 4–9 name the runner."),
        ("DeepRiPe",None,"model run",[55],"Predicted variant effects on binding of six RNA-binding proteins; the Reporting Summary identifies the authors' code."),
        ("SpliceAI",None,"annotation input",[53],"Took the maximum of four supplied delta scores. Table S3 lists VEP 109, whereas the Reporting Summary excludes SpliceAI from its general VEP attribution."),
        ("AbSplice DNA",None,"annotation input",[54],"Used released Zenodo scores and took the maximum predicted effect across tissues."),
        ("CADD",None,"annotation input",[50,56],"Used CADD annotations supplied via VEP, including a PHRED-scaled threshold."),
        ("Condel",None,"annotation input",[50],"Used VEP's Condel protein-effect score."),
        ("SIFT",None,"annotation input",[40,50,66],"Used VEP's SIFT score, including classification for the STAAR benchmark."),
        ("PolyPhen-2",None,"annotation input",[40,50],"Used VEP's PolyPhen-2 score; combined it with SIFT to define disruptive missense variants."),
        ("PrimateAI",None,"annotation input",[50],"Used the original PrimateAI score via VEP. P141 instead uses PrimateAI-3D annotation weights."),
        ("AlphaMissense",None,"annotation input",[50],"Used precomputed variant scores specified in Table S3."),
        ("PLINK","1.9","direct",[62],"Clumped GWAS summary statistics to select independent common variants for conditional tests."),
        ("Polygenic Score Catalog",None,"reference data",[64],"Obtained published common-variant PRS weights."),
        ("R stats","R 4.2.0","direct",[71],"Used stats::lm for linear prediction and stats::glm with binomial() for logistic prediction. No separate stats version was given."),
    ],
}

FOCAL = {
    "PheWAS R package": (r"\bphewas(?:s)?\b|\bcreatePhewasTable\b", {"P090":41,"P141":60,"P147":26,"P235":14}),
    "bgen writer": (r"\bbgen\b|bgenix|bgen[-_]reader",{"P154":38}),
    "LOFTEE": (r"\bloftee\b|\b(?:lof|loss[- ]of[- ]function)[- ]transcript[- ]effects?[- ]estimat(?:or|ion)",{"P023":76,"P106":45,"P141":59,"P142":34,"P159":35,"P194":10,"P204":33,"P210":18,"P220":14}),
}

P154_REPORT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM2_ESM.pdf"
P141_REPORT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM2_ESM.pdf"
P141_SUP = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM1_ESM.pdf"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def download(source, sha):
    with urllib.request.urlopen(source, timeout=60) as response:
        data = response.read()
    if digest(data) != sha:
        raise ValueError("Unexpected edition of " + source)
    return data


def supplements():
    import pypdf
    result = {}
    receipts = Path(__file__).resolve().parents[3] / "docs/literature/deeprvat/STUDY-METHODS-REFERENCES.json"
    report_refs = json.loads(receipts.read_text(encoding="utf-8"))["files"]
    sources = [
        ("P141_reporting", P141_REPORT, "7c5cd97ac7dd4f05dda6ddfc83387e4e608f7de21b9567a131410b508ea371c4", 1, ["SAIGE-GENE+"]),
        ("P141_note_2", P141_SUP, "f0fce73b1e31cb7b3d38d60a7467061189258d8ad47cebd8a49e0d5f01326fd0", 4, ["PrimateAI-3D", "annotation scores as weights", "ensemble of 30 models"]),
        ("P154_reporting", P154_REPORT, "42009abff326844c9d7e6653929d90ece08ce7e1e299c2f79aa8c6f9ad14e2e9", 1,
         ["DeepRVAT(v1.0)", "python (3.8)", "samtools (1.9)", "bgen package (v1.6.1)", "Kipoi-veff2", "VEP v109"]),
    ]
    for key, url, sha, page, anchors in sources:
        data = download(url,sha)
        pdf = pypdf.PdfReader(io.BytesIO(data))
        text = " ".join(pdf.pages[page-1].extract_text().split())
        for anchor in anchors:
            if anchor.lower() not in text.lower():
                raise ValueError(f"Missing {key} page {page} anchor: {anchor}")
        result[key] = {"source":url,"sha256":sha,"pdf_page":page,"anchors":anchors}
        if key.endswith("_reporting"):
            reference = report_refs[url.rsplit("/",1)[1]]
            if not (reference["full_generation_readback_verified"] and reference["sha256"] == sha
                    and reference["bytes"] == len(data) and reference["source"] == url):
                raise ValueError("Reporting-summary restoration record differs from source: " + key)
            result[key]["restore_reference"] = reference["uri"] + "#" + reference["generation"]
    url, sha = FILES[P154]
    with ZipFile(io.BytesIO(download(url,sha))) as book:
        strings = ["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet3.xml"))
        sources = {}
        for row in sheet.findall(".//{*}row"):
            cells = {re.match(r"[A-Z]+",c.get("r")).group():strings[int(c.findtext("{*}v"))]
                     for c in row if c.get("t")=="s"}
            if "A" in cells and "C" in cells and row.get("r")!="1":
                sources["A"+row.get("r")+":C"+row.get("r")] = [cells["A"],cells["C"]]
    result["P154_table_S3"] = {"source":url,"sha256":sha,"excel_sheet": "Table S3 | Annotations","annotation_and_source_columns":sources}
    return result


def anchor(row):
    return {"paragraph":row["paragraph_index"],"section":row["section"],"paragraph_sha256":digest(row["text"].encode())}


def census(frozen, papers):
    components, candidates = {}, defaultdict(dict)
    list_count = 0
    for paper in papers:
        pid = paper["paper_id"]
        with gzip.open(frozen/(paper["pmcid"]+".xml.gz")) as file:
            data = file.read()
        if digest(data) != paper["xml_sha256"]:
            raise ValueError("Frozen XML changed: "+pid)
        root = ET.fromstring(data)
        rows = paragraphs(root)
        items = list(list_item_paragraphs(root))
        list_count += len(items)
        by_index = {x["paragraph_index"]:x for x in rows}
        if pid in ROLES:
            components[pid] = {"doi":paper["doi"],"xml_sha256":paper["xml_sha256"],"methods":[
                {"name":name,"edition":edition,"role":role,"use":use,"paragraph_anchors":[anchor(by_index[i]) for i in indices]}
                for name, edition, role, indices, use in ROLES[pid]]}
        for name, (pattern, reviewed) in FOCAL.items():
            hits = [r for r in rows if re.search(pattern,r["match_text"],re.I)]
            matching_items = [item for item in items if re.search(pattern,item["match_text"],re.I)]
            if hits or matching_items:
                key = reviewed.get(pid)
                if key and key not in [r["paragraph_index"] for r in hits]:
                    raise ValueError("A reviewed use is missing: "+name+" "+pid)
                candidates[name][pid] = {"disposition":"named software or annotation use" if key else "study term or format only",
                                         "matching_paragraphs":[r["paragraph_index"] for r in hits]}
                if matching_items:
                    candidates[name][pid]["matching_list_items"] = [
                        {"xml_id":item["xml_id"],"list_paragraph_ordinal":item["list_paragraph_ordinal"],
                         "xpath":item["xpath"],"section":item["section"],"paragraph_sha256":digest(item["text"].encode())}
                        for item in matching_items]
                if key:
                    candidates[name][pid]["primary_anchor"] = anchor(by_index[key])
    if len(papers)!=250 or set(components)!=set(ROLES):
        raise ValueError("Unexpected frozen paper cohort")
    for name, (_, reviewed) in FOCAL.items():
        if not set(reviewed).issubset(candidates[name]):
            raise ValueError("Named software paper missing: "+name)
    return {"frozen_papers":len(papers),"list_item_paragraphs_separately_checked":list_count,"paper_methods":components,"named_package_census":candidates}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frozen_xml",type=Path)
    parser.add_argument("papers_json",type=Path)
    parser.add_argument("output_json",type=Path)
    args = parser.parse_args()
    logging.getLogger("pypdf").setLevel(logging.ERROR)
    with args.papers_json.open(encoding="utf-8") as handle:
        records = census(args.frozen_xml,json.load(handle))
    records["supplementary_sources"] = supplements()
    args.output_json.write_text(json.dumps(records,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
