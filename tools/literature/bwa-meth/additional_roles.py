"""Verify all named occurrences of the seven additional P174 analysis tools in the fixed corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

# Each tuple selects the primary source paragraph and records only the operation that the paper supports.
FAMILIES = {
    "mutpred2": ("MutPred2", r"MutPred[- ]?2", "Missense-variant effect prediction", {
        "P174": (6, None, "Used MutPred2 scores and the specified deleteriousness cutoff when assessing missense variants.")}),
    "vest4": ("VEST4", r"VEST[- ]?4", "Missense-variant scoring", {
        "P103": (8, None, "Compared VEST4 scores with popEVE for distinguishing variants linked to severe versus moderate clinical outcomes. The paper does not establish a fresh VEST4 run."),
        "P174": (6, None, "Used VEST4 scores alongside other predictors to assess missense variants.")}),
    "bayesdel": ("BayesDel", r"BayesDel(?:[_-](?:addAF|noAF))?", "Variant deleteriousness scoring", {
        "P103": (8, None, "Compared BayesDel scores with popEVE across variants stratified by clinical severity. The paper does not establish a fresh BayesDel run."),
        "P174": (6, None, "Used BayesDel predictions when evaluating potential deleterious effects of missense variants.")}),
    "image-studio": ("Image Studio", r"Image\s*Studio(?:\s+Lite)?", "Gel and immunoblot image analysis", {
        "P001": (32, None, "Quantified gel bands with Image Studio and normalized them to a loading control."),
        "P018": (84, None, "Analyzed Western blot images with ImageStudio using background-lane fluorescence for normalization."),
        "P020": (31, "5.2.5", "Used ImageStudio Lite 5.2.5 with the Odyssey CLx system to scan and visualize immunoblots."),
        "P057": (53, "5.2", "Used Image Studio Lite 5.2 to quantify product bands in gel images from the reported assays."),
        "P144": (34, None, "Analyzed immunoblots using the Odyssey CLx imager and Image Studio Lite."),
        "P174": (13, None, "Quantified protein levels in Western blots with Image Studio before statistical analysis.")}),
    "methyldackel": ("MethylDackel", r"MethylDackel", "Cytosine methylation calling", {
        "P174": (19, None, "Extracted methylation calls from deduplicated alignments. Regional methylation rates from MethylDackel output were used for the heatmap.")}),
    "metilene": ("metilene", r"metilene", "Differentially methylated region detection", {
        "P174": (19, None, "Called differentially methylated regions between cases and controls with at least 10 CpGs, absolute methylation difference of at least 0.1, and adjusted P < 0.05. The episignature used a stricter adjusted P < 0.01.")}),
    "seaborn": ("seaborn", r"seaborn", "Statistical visualization and clustering", {
        "P009": (68, "0.12.2", "Used regplot for cell-type proportion against age with 95% confidence intervals and kdeplot for predicted-age distributions."),
        "P014": (76, None, "Used seaborn to create PCA scatter plots and hierarchically clustered heatmaps."),
        "P072": (21, "0.11.2", "Used seaborn 0.11.2 with matplotlib to produce analytical plots, including quantile–quantile plots."),
        "P157": (71, "0.11.1", "Listed seaborn 0.11.1 among the software used for analysis and visualization. The software statement does not attribute an individual plot."),
        "P174": (20, None, "Used seaborn.clustermap for hierarchical clustering and heatmap visualization of regional methylation."),
        "P250": (52, "0.12.2", "Reported using seaborn 0.12.2 in its Python visualization environment. The package statement does not identify an individual plot.")})}


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes, matches = {}, {name: {} for name in FAMILIES}
    patterns = {name: re.compile(r"(?<![\w])(?:" + spec[1] + r")(?![A-Za-z_])", re.I) for name, spec in FAMILIES.items()}
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        hashes[pid] = hashlib.sha256(xml).hexdigest()
        if hashes[pid] != paper["xml_sha256"]:
            raise ValueError("Source XML differs for " + pid)
        for paragraph in paragraphs(ET.fromstring(xml)):
            for name, pattern in patterns.items():
                match = pattern.search(paragraph["text"])
                if not match:
                    continue
                pointer = dict(index=paragraph["paragraph_index"], section=paragraph["section"], matched_text=match.group(),
                               sha256=hashlib.sha256(paragraph["text"].encode()).hexdigest())
                item = matches[name].setdefault(pid, dict(pmcid=paper["pmcid"], xml_sha256=hashes[pid], passages=[]))
                item["passages"].append(pointer)
    if len(hashes) != 250:
        raise ValueError("Incomplete fixed 250-paper corpus")
    for name, (_, _, _, roles) in FAMILIES.items():
        if set(matches[name]) != set(roles):
            raise ValueError(f"Literal role census differs for {name}: {sorted(set(matches[name]) ^ set(roles))}")
        for pid, (index, version, description) in roles.items():
            item = matches[name][pid]
            item["primary"], = [p for p in item["passages"] if p["index"] == index]
            item.update(version=version, use_summary=description)
    return dict(status="PASS", articles=250, reviewed_named_tools=len(matches),
                reviewed_new_observations=sum(map(len, matches.values())),
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(), applications=matches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    obj = audit(args.xml_cache)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes((json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode())
