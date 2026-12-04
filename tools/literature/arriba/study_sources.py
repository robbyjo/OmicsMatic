"""Rebuild the two Arriba study roles from the fixed paper cohort and original JATS."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from illumina_study_catalog import paragraphs, verify_roles

PATTERN = re.compile(r"\bArriba\b", re.I)
PAPERS = ROOT / "docs/literature/omics-2023-2026/papers.json"
OUTPUT = ROOT / "docs/literature/arriba/SOURCE-ROLES.json"
SPEC = {
    "P082": dict(
        role="Bulk RNA-seq fusion transcript detection in complex-karyotype acute myeloid leukemia",
        use_summary="Demultiplexed per-sample FASTQ reads were aligned to GRCh38 with chimeric detection and two-pass STAR 2.5.3a. Arriba 1.2.0 processed Aligned.out.bam with the separate Chimeric.out.sam to produce the predictions that passed its filters.",
        scope="The paper names the two STAR outputs and the filtering step. Its exact STAR switches, Arriba command, filter thresholds, blacklist and annotation release are unspecified. Supplementary Fig. 3c provides a CK397 RNA junction between the RPN1-adjacent intergenic region and MECOM. Strand-seq and optical genome mapping support the underlying rearrangement in separate assays.",
        version_reported="1.2.0", primary_paragraph_index=53,
        author_repository=dict(repository="amleppa/scNOVA-CITE_paper",
                               commit="34dba322b1be72b40ca4c0e76fe31fada5668f66", blobs=80, scripts_scanned=8,
                               scripts_naming_arriba_or_caller_files=0),
        method_detail=dict(aligner="STAR 2.5.3a", reference_build="GRCh38", alignment_passes=2,
                           chimeric_detection=True, alignment_input="Demultiplexed bulk RNA-seq FASTQs",
                           caller_inputs=["Aligned.out.bam", "Chimeric.out.sam"],
                           selection="Arriba filter-passing calls", literal_caller_command=None),
        result_paragraphs=[7, 10], additional_source_paragraphs=[63],
        source_data=dict(bulk_rna="E-MTAB-14420 / ERP163870", public_ck397="ERR13632337",
                         other_assays_controlled="EGAS00001007436 covers Strand-seq and CITE-seq.")),
    "P089": dict(
        role="RNA-seq fusion detection in B-cell lymphoma samples and cell lines",
        use_summary="The authors mapped RNA-seq with STAR 2.7.3a, called RNA-supported fusions using Arriba 2.3.0, and checked them in IGV. Extended Data Fig. 7b reports PVT1–ZCCHC7 in SUDHL6 and CD274–ZCCHC7 in RCK8. Panel c describes three primary DLBCL RNA-supported rearrangements.",
        scope="The investigators give no full RNA-seq command, caller parameters, associated reference release or filter thresholds. Panel a is a DNA-level finding in a separate primary case. Panel d reports PAX5–ZCCHC7 in an external St. Jude B-ALL portal cohort. Neither panel provides two additional RNA caller validations.",
        version_reported="2.3.0", primary_paragraph_index=38,
        author_repository=dict(repository="ForceField17/WatchDHL",
                               commit="0c2acf16705d189007f140e2b210c2b900994892", blobs=506, scripts_scanned=105,
                               scripts_naming_arriba_or_caller_files=0,
                               external_panel_inputs=["ZCCHC7_fusion_in_BALL/Incidance/Fraction.txt",
                                                      "ZCCHC7_fusion_in_BALL/data.txt"],
                               external_panel_scope="These files provide incidence counts and expression/group labels for the external hematopoietic cohort in panels d/e."),
        method_detail=dict(aligner="STAR 2.7.3a", reference_build=None, alignment_passes=None,
                           chimeric_detection=None, alignment_input="RNA-seq",
                           caller_inputs=None, selection="RNA-supported fusions were checked in IGV.",
                           literal_caller_command=None),
        result_paragraphs=[9, 10, 11, 16], additional_source_paragraphs=[],
        source_data=dict(cell_lines="GSE207388 / PRJNA854968", SUDHL6="GSM6285350 / SRR19938568",
                         RCK8="GSM6285344 / SRR19938574", primary_tumors="phs000235.v20.p6",
                         other_data="The paper also names PRJNA523380 for cell lines and phs003398.v1.p1 for longitudinal WGS."))
}


def digest(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def anchor(row):
    return dict(paragraph_index=row["paragraph_index"], section=row["section"], paragraph_sha256=digest(row["text"]))


def check_author_repository(record):
    repo, commit = record["repository"], record["commit"]
    def get(url):
        with urlopen(Request(url, headers={"User-Agent": "OmicsMatic source audit"}), timeout=60) as response:
            return response.read()
    tree = json.loads(get(f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"))
    require_complete = not tree["truncated"] and tree["sha"] == commit
    files = [x for x in tree["tree"] if x["type"] == "blob"]
    if not require_complete or len(files) != record["blobs"]:
        raise ValueError("Original repository tree differs: " + repo)
    extensions = {".r", ".rmd", ".sh", ".py", ".nf", ".smk", ".ipynb", ".yaml", ".yml"}
    scripts = [x for x in files if Path(x["path"]).suffix.lower() in extensions and x["size"] <= 6_000_000]
    def matches(file):
        raw = get(f"https://raw.githubusercontent.com/{repo}/{commit}/" + quote(file["path"]))
        if hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() != file["sha"]:
            raise ValueError("Repository content differs: " + file["path"])
        return bool(re.search(rb"arriba|chimeric\.out\.sam|fusions\.tsv", raw, re.I))
    with ThreadPoolExecutor(6) as pool:
        count = sum(pool.map(matches, scripts))
    if (len(scripts), count) != (record["scripts_scanned"], record["scripts_naming_arriba_or_caller_files"]):
        raise ValueError("Published author script census differs: " + repo)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true", help="Write the source role JSON; otherwise check it.")
    parser.add_argument("--verify-author-scripts", action="store_true",
                        help="Check each pinned analysis script (up to 6 MB) for Arriba and its caller files.")
    args = parser.parse_args()
    cohort = json.loads(PAPERS.read_bytes())
    records = {}
    for paper in cohort:
        raw = gzip.decompress((args.xml_cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("JATS changed for " + paper["paper_id"])
        article = ET.fromstring(raw)
        rows = list(paragraphs(article))
        named = [dict(**anchor(r), matched_text=m[0]) for r in rows if (m := PATTERN.search(r["match_text"]))]
        if not named:
            continue
        pid = paper["paper_id"]
        settings = SPEC[pid].copy()
        if args.verify_author_scripts:
            check_author_repository(settings["author_repository"])
        by_index = {row["paragraph_index"]: row for row in rows}
        for field in ("result_paragraphs", "additional_source_paragraphs"):
            settings[field] = [anchor(by_index[i]) for i in settings[field]]
        ids = ("Fig13", "Fig15") if pid == "P089" else ()
        figures = []
        for xml_id in ids:
            fig = article.find(".//fig[@id='" + xml_id + "']")
            caption = " ".join("".join(fig.find("caption").itertext()).split())
            figures.append(dict(xml_id=xml_id, label=fig.findtext("label"), caption_sha256=digest(caption),
                                names_caller=bool(PATTERN.search(caption)), url=paper["fulltext_url"].rstrip("/") + "/#" + xml_id))
        records[pid] = dict(**settings, **{k: paper[k] for k in ("doi", "pmcid", "xml_sha256")},
                            review_disposition="direct", named_paragraphs=named, figure_anchors=figures)
    if records.keys() != SPEC.keys():
        raise ValueError("Named paper population differs from the reviewed cases")
    data = dict(checked_papers=len(cohort), roles=dict(arriba=records))
    verify_roles(cohort, args.xml_cache, data, dict(arriba=PATTERN))
    if args.write:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_bytes((json.dumps(data, ensure_ascii=False, indent=2) + "\n").encode())
    elif json.loads(OUTPUT.read_bytes()) != data:
        raise ValueError("Published source roles differ")
    print("Verified %d papers and %d directly named Arriba studies." % (len(cohort), len(records)))


if __name__ == "__main__":
    main()
