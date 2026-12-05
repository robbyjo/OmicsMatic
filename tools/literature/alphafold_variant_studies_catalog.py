"""Review the four inherited-variant structure studies, preserving the other AlphaFold records."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import rctd_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import paragraphs, review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "ce6c011bb2cdb9d708f716e33fee6b92f5522303"
SOURCE = "docs/literature/alphafold-variant-studies/SOURCE-ROLES.json"
GUIDE = "alphafold-variant-studies.md"
ROLES = {
    "P178": ("Compare wild-type and variant JAG1 structures in a local residue window",
             "AlphaFold2 supplied JAG1 structures. The authors aligned residues 31–333 in PyMOL and measured local C-alpha RMSD within 15 residues on either side of the variant. FoldX and Rosetta supplied separate stability estimates.",
             "The published structure comparison needs the original wild-type and variant coordinates, residue correspondence and alignment choices. A lookup of a canonical JAG1 model cannot reproduce the variant comparison.", "2", [10, 16, 20]),
    "P197": ("Combine experimentally resolved and homology-modeled MARK2 domains",
             "The authors incorporated AlphaFold2 information when combining the modeled KA1 domain of human MARK2 with the kinase and ubiquitin-associated domains from experimental structure 1ZMU.",
             "The integration step also depends on the KA1 homology model and experimental domain coordinates. The paper does not name an AlphaFold2 release revision.", "2", [9]),
    "P226": ("Compare TMEM184B structures and assess confidence for five observed missense variants",
             "The study used AlphaFold with MMseqs2 for the native protein and five variants. It assessed pLDDT and predicted aligned error, examined Ramachandran plots, and visualized the model overlays in PyMOL.",
             "The model-selection criteria, confidence data and isoform are needed to reproduce the published comparisons. Molecular structure predictions are one part of the study's functional evidence.", None, [8, 27, 29]),
    "P232": ("Examine JAG1 membrane-expression assay results in structural context",
             "The authors used ColabFold 1.5.5 for JAG1 modeling, compared variant pTM scores, and reported pTM and interface pTM for a JAG1–NOTCH2 complex. They aligned a modeled complex to the deposited 5UK5 structure in PyMOL.",
             "RCSB identifies 5UK5 as rat Jagged1 bound to Notch1. The publication names Notch1 in Methods and Notch2 in a Results description of that experimental comparator. The human JAG1–NOTCH2 complex in the study is a prediction.", None, [25, 34, 37]),
}


def totals():
    old = previous.totals()
    return dict(old, reviewed_uses=old["reviewed_uses"] + len(ROLES), pending_uses=old["pending_uses"] - len(ROLES))


def census(papers, cache, pattern):
    records = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in ROLES:
            continue
        data = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(data).hexdigest() == paper["xml_sha256"], "Article XML changed: " + pid)
        anchors = []
        for row in paragraphs(ET.fromstring(data)):
            match = pattern.search(row["match_text"])
            if match:
                anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=match[0]))
        role, summary, scope, version, indexes = ROLES[pid]
        require([a["paragraph_index"] for a in anchors] == indexes, "Named passages differ: " + pid)
        records[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                            named_paragraphs=anchors, role=role, use_summary=summary, scope=scope,
                            version_reported=version, review_disposition="direct")
    require(set(records) == set(ROLES), "Selected paper population changed")
    return dict(selected_papers=len(ROLES), cohort_papers=len(papers), roles={"alphafold":records},
                deposited_experimental_comparator="https://www.rcsb.org/structure/5UK5")


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[n]) for n in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "Previous inventory changed")
    tool = next(t for t in tools if t["id"] == "alphafold")
    roles = census(papers,cache,re.compile(tool["pattern"], re.I))
    rows = review_uses(papers,ledger,"alphafold",roles["roles"]["alphafold"],SOURCE)
    require(tool["paper_count"] == len(tool["papers"]) == 15 and set(rows) <= set(tool["papers"]), "AlphaFold inventory differs")
    tool.update(source_role_qualification=SOURCE, source_roles_reviewed=len(rows))
    summary.update(reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=
                   summary["paper_tool_observations"] - len(ledger["reviews"]))
    expected = totals()
    require(validate(papers,tools,summary,ledger,registry) == expected, "Partial review changed unrelated counts")
    after = {n:encode(v) for n,v in zip(keys,(papers,tools,summary,ledger))}
    notice = ("Protein structure models in four inherited-variant studies",
              f"{expected['papers']} papers · {expected['scoped_families']} validated tool families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} reviewed observations · "
              f"{expected['pending_uses']} pending observations · {expected['missing_labels']} missing labels",
              "Four reviews distinguish structure prediction, structural comparison, confidence measures and experimental coordinates.",
              "RCSB identifies the 5UK5 comparator as rat Jagged1 bound to Notch1. Replaying variant-specific predictions needs the original model inputs and coordinates.",
              GUIDE,"alphafold-variants-notice","rctd-standard-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool,rows)], None, notice,
                                      guide_label="Study roles and structural references"))
    # The plan table counts all papers using the tool, including those outside the selected group.
    plan = after[META[6]].decode()
    replacement = "| "+tool["name"]+" | "+str(tool["paper_count"])+" |"
    plan, changed = re.subn(r"(?m)^\| "+re.escape(tool["name"])+r" \| 4 \|", lambda _:replacement, plan)
    require(changed == 1, "Partial source review must retain the original paper count")
    after[META[6]] = plan.encode()
    update_checksums(before,after)
    return before,after,roles


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    old,new,roles=transition(args.xml_cache)
    source=ROOT/SOURCE
    if args.apply and not source.exists():
        source.parent.mkdir(parents=True,exist_ok=True)
        with source.open("xb") as stream:
            stream.write(encode(roles))
    require(source.read_bytes()==encode(roles),"Source role record differs")
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
