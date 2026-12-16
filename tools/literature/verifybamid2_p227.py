"""Reconcile the P227 WGS exclusions, original public tables and the controlled INTERVAL deposit."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from verifybamid_public_papers import worksheet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, type=Path)
    stage = parser.parse_args().stage
    article = ET.parse(stage / "article.xml")
    text = lambda e: " ".join("".join(e.itertext()).split())
    paragraphs = [text(p) for p in article.iter("p")]
    methods, = [p for p in paragraphs if "118 with >3% FreeMix (VerifyBamID2)" in p]
    patterns = {
        "sequenced": r"WGS was performed on ([\d,]+) samples",
        "removed_union": r"We removed ([\d,]+) samples",
        "coverage_below_12x": r"including ([\d,]+) samples with coverage below",
        "nonreference_discordance_above_3_percent": r"([\d,]+) with >3% non-reference discordance",
        "freemix_above_3_percent": r"([\d,]+) with >3% FreeMix",
        "identity_check_failures": r"([\d,]+) samples failing identity checks",
        "sample_swaps": r"([\d,]+) samples swapped", "sex_check_failures": r"([\d,]+) samples failing sex checks",
        "duplicates": r"([\d,]+) duplicates", "possible_contamination": r"([\d,]+) samples with possible contamination",
        "retained_wgs": r"across ([\d,]+) participants"
    }
    counts = {key:int(re.search(pattern,methods).group(1).replace(",","")) for key,pattern in patterns.items()}
    if counts["sequenced"] - counts["removed_union"] != counts["retained_wgs"]:
        raise ValueError("The paper's WGS denominators do not reconcile")
    reasons = {k:v for k,v in counts.items() if k not in {"sequenced","removed_union","retained_wgs"}}
    assert counts["sequenced"] == 12354 and counts["retained_wgs"] == 11863
    assert counts["freemix_above_3_percent"] == 118 and sum(reasons.values()) == 668
    wb = stage / "mmc2.xlsx"
    if hashlib.sha256(wb.read_bytes()).hexdigest() != "26ddc08f99876a2c9e3ee36131e8ff4db96981207c7f6ceac0dc076dc6386ccb":
        raise ValueError("Wrong supplementary workbook")
    gene_counts = []
    for sheet in [2,3]:
        genes = [r["A"] for r in worksheet(wb,sheet) if re.fullmatch("ENSG[0-9]+", r.get("A",""))]
        if len(set(genes)) != len(genes):
            raise ValueError("Duplicate gene IDs in the published gene-QC sets")
        gene_counts.append(len(genes))
    assert gene_counts == [129,8650]
    releases = [json.loads((stage/n).read_bytes()) for n in ["EGA-WGS.json","EGA-RNA.json"]]
    listing = json.loads((stage / "ega-public-files.json").read_text())
    assert len(listing) == len({r["accession_id"] for r in listing}) == 94
    labels = Counter("numeric_extension_label" if str(r["extension"]).isdigit() else r["extension"] for r in listing)
    assert labels == {"vcf.gz":48,"numeric_extension_label":46}
    policy = json.loads((stage / "EGA-policy.json").read_text())
    assert releases[0]["access_type"] == "controlled" and releases[0]["policy_accession_id"] == policy["accession_id"]
    repo = json.loads((stage / "authors-tree.json").read_text())
    individual_files = [r["path"] for r in repo["tree"] if r["path"].lower().endswith((".selfsm", ".bam", ".cram", ".pileup"))]
    assert not repo.get("truncated") and not individual_files
    result = dict(paper="P227", doi="10.1016/j.ajhg.2024.06.017", edition_reported=None, WGS_counts=counts,
                  distinct_excluded=counts["removed_union"], nonexclusive_reason_memberships=sum(reasons.values()),
                  memberships_beyond_one_per_removed_sample=sum(reasons.values())-counts["removed_union"],
                  strict_cutoff=dict(statistic="FREEMIX",operator=">",fraction=0.03),
                  supplementary_gene_tables={"S1_removed_genes":gene_counts[0],"S2_inactive_genes":gene_counts[1]},
                  public_genotype_deposit={"accession":releases[0]["accession_id"],"access":releases[0]["access_type"],
                    "policy":policy["accession_id"],"DAC":policy["dac_accession_id"],"public_file_records":len(listing),
                    "format_labels":dict(labels),"numeric_labels_have_unresolved_format":True,
                    "declared_bytes":sum(v["filesize"] for v in listing)},
                  RNA_deposit={"accession":releases[1]["accession_id"],"access":releases[1]["access_type"]},
                  author_source={"commit":repo["sha"],"tree_entries":len(repo["tree"]),"alignment_or_score_files":individual_files},
                  original_participant_fits="Skipped. Obtain approved WGS alignments or original .selfSM tables, the executed release and its SVD references. Individual exclusions cannot be derived from aggregate counts.")
    files=["mmc2.xlsx","article.xml","EGA-WGS.json","EGA-RNA.json","EGA-policy.json","ega-public-files.json","authors-tree.json"]
    result["source_sha256"]={f:hashlib.sha256((stage/f).read_bytes()).hexdigest() for f in files}
    (stage/"P227-RESULTS.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
