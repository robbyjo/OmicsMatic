"""Reconcile the fixed-corpus paper catalog to its independently reviewed P135/P177/P189/P239 sources."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    ref=args.root/"docs/literature/temr/COMPANION-TOOLS.json"
    companion=json.loads(ref.read_text(encoding="utf-8"))
    papers=json.loads((args.root/"docs/literature/omics-2023-2026/papers.json").read_text(encoding="utf-8"))
    by_id={p["paper_id"]:p for p in papers}
    matched={p["paper_id"]:u for p in papers for u in p["tools"] if u["tool_id"]=="mendelianrandomization"}
    assert len(by_id)==250 and set(matched)=={"P135","P177","P239"}
    evidence=companion["tools"]["MendelianRandomization"]
    assert set(evidence)==set(matched)|{"P189"}
    rows=[]
    for pid,item in sorted(evidence.items()):
        row={"paper":pid,"doi":item["doi"],"pmcid":item["pmcid"],"source_disposition":item["disposition"],
             "role":item["role"],"reported_version":item["reported_version"],"anchors":item["source_anchors"]}
        if pid in matched:
            u=matched[pid]
            row.update(catalog_locator=u["evidence_locator"],catalog_source_kind=u["evidence_source_kind"],
                       catalog_evidence_sha256=u["evidence_paragraph_sha256"])
            if pid=="P177":
                row["scripts"]=[f for f in companion["targeted_author_files"] if f["study"]=="P177-simulation" and
                                "MendelianRandomization::mr_ivw" in f.get("code_calls",{})]
                assert len(row["scripts"])==7 and any(f["sha256"]==u["evidence_paragraph_sha256"] for f in row["scripts"])
            else:
                assert any(a["text_sha256"]==u["evidence_paragraph_sha256"] for a in item["source_anchors"])
        elif pid=="P189":
            row["primary_analysis_source"]=next(f for f in companion["targeted_author_files"]
                                               if f["study"].startswith("P189") and f["file"]=="2_sample_MR.R")
        rows.append(row)
    result={"fixed_papers":len(papers),"companion_source":"docs/literature/temr/COMPANION-TOOLS.json",
            "companion_sha256":hashlib.sha256(ref.read_bytes()).hexdigest(),
            "direct_uses":len(matched),"excluded_resource_mentions":1,"rows":rows}
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
