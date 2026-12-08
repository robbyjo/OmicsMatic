"""Cross-check P227's saved authors' notebooks against the primary article and supplements."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

COMMIT = "dbedae20b640a22c7c394a2bbc16be08505db698"
REPO = "https://github.com/tvdStichele/interval_misexpression_manuscript"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339615.1/"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def text(node):
    return " ".join("".join(node.itertext()).split())


def analyze(stage):
    author = stage / "analysis/author"
    files = {p.name: p for p in author.rglob("*.ipynb")}
    tree = json.loads((stage/"refs/author-tree.json").read_bytes())
    git_blobs = {e["path"]:e["sha"] for e in tree["tree"] if e["type"]=="blob"}
    for path in sorted(author.rglob("*")):
        if path.is_file():
            data = path.read_bytes()
            assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest() == git_blobs[path.relative_to(author).as_posix()]
    article = ET.parse(stage/"refs/article.xml")
    sections = {n.findtext("title"):text(n) for n in article.findall(".//sec")}
    methods = sections["Identification of fusion transcripts"]
    findings = sections["Deletions and duplications lead to chimeric misexpression via transcript fusion"]
    for phrase in ("1.10.1","50 kb","max sensitivity","FusionInspector validate"):
        assert phrase in methods
    for phrase in ("12 fusion transcripts","10 as high evidence and 2 as low evidence","3 were associated with duplications and 7 with deletions","1,664 residues"):
        assert phrase in findings
    scripts={p.name:p.read_text() for p in author.rglob("*.sh")}
    discovered=scripts["star_fusion_max_sensitivity.sh"]
    stringent=scripts["star_fusion_stringent_qc.sh"]
    base_flags=["--STAR_max_mate_dist 50000","--no_annotation_filter"]
    assert all(x in discovered and x in stringent for x in base_flags)
    assert "--max_sensitivity" in discovered and "--max_sensitivity" not in stringent
    assert all(x in stringent for x in ("--FusionInspector validate","--denovo_reconstruct","--examine_coding_effect"))
    notebooks = {}
    for f in ("select_rna_id_for_star_fusion","filter_star_fusion_max_sensitivity","filter_star_fusion_stringent","gas7_myh1_example"):
        p = files[f+".ipynb"]
        counts = {}
        for cell in json.loads(p.read_text())["cells"]:
            for out in cell.get("outputs",[]):
                for line in "".join(out.get("text","")).splitlines():
                    m = re.fullmatch(r"(Number of .+|Total number of .+|Total residues (?:left|right)): ([0-9]+(?:\.0)?)",line.strip())
                    if m:
                        counts[m[1]] = int(float(m[2]))
        notebooks[f] = dict(path=p.relative_to(author).as_posix(),sha256=sha(p.read_bytes()),counts=counts)
    d = notebooks["filter_star_fusion_max_sensitivity"]["counts"]
    v = notebooks["filter_star_fusion_stringent"]["counts"]
    aa = notebooks["gas7_myh1_example"]["counts"]
    assert (d["Number of fusion transcripts"],d["Number of fusion IDs where all carriers have a low evidence fusion"],
            v["Number of different fusion gene pairs (stringent QC) in cis to variant"],v["Number of fusion IDs where all carriers have a high evidence fusion"])==(12,17,10,12)
    assert aa["Total residues left"]+aa["Total residues right"]==aa["Number of amino acids in new protein"]==1664
    source_d = "".join("".join(c["source"]) for c in json.loads(files["filter_star_fusion_max_sensitivity.ipynb"].read_text())["cells"])
    source_v = "".join("".join(c["source"]) for c in json.loads(files["filter_star_fusion_stringent.ipynb"].read_text())["cells"])
    assert ".fusion_id.isin(fusion_id_consistent)" in source_d and ".vrnt_id.isin(vrnt_id_consitent_fusion_stringent)" in source_v
    with ZipFile(stage/"refs/mmc2.xlsx") as book:
        sheets = [s.get("name") for s in ET.fromstring(book.read('xl/workbook.xml')).iter() if s.tag.endswith("}sheet")]
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        descr = []
        for row in ET.fromstring(book.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            vals = [strings[int(x.findtext("{*}v"))] for x in row.findall("{*}c") if x.get("t")=="s"]
            if len(vals)>=2 and row.get("r")!="1": descr.append(vals[:2])
        assert sheets==["README",*[f"Table S{i}" for i in range(1,9)]]
    caption = (stage/"analysis/supp.txt").read_text().rsplit("Figure S14.",1)[1].split("Figure S15.",1)[0]
    observed = ["KARS1–CPHXL","STON2–LINC02308","BOD1L1–LINC01097","FBXO8–LINC02268"]
    assert all(p in caption for p in observed) and caption.count("DUP chr")==2 and caption.count("DEL chr")==2
    assert "breakpoint positions have been" in caption and "approximated" in caption
    return dict(status="PASS_PUBLISHED_OUTPUT_AUDIT",paper="P227",doi="10.1016/j.ajhg.2024.06.017",repository=REPO,commit=COMMIT,
                study_version="STAR-Fusion 1.10.1; a separate FusionInspector version was not stated.",notebooks=notebooks,
                published=dict(discovery_pairs=12,high_pairs=10,low_pairs=2,high_deletion_pairs=7,high_duplication_pairs=3,
                               example_predicted_residues=1664,s14_sashimi_panels=4,s14_deletion_panels=2,s14_duplication_panels=2),
                supplemental_sheet_titles=descr,source_keys=dict(discovery="event ID across qualifying variants",validation="variant ID with at least one qualifying exact event"),
                data_limit="RNA EGAD00001008015 and WGS EGAD00001008661 require access. Published figure, notebook and supplemental aggregates were checked; exact cohort call tables, RNA-carrier linkage and assayed negatives were unavailable.")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",type=Path)
    stage=parser.parse_args().stage
    (stage/"STUDY-PUBLICATION.json").write_text(json.dumps(analyze(stage),indent=2)+"\n")
