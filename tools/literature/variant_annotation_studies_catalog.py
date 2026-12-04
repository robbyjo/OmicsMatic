"""Replay the ANNOVAR, REVEL and AlphaMissense paper review against its frozen catalog."""
import argparse
import json
from pathlib import Path
import subprocess

import missense_predictors_catalog as previous
from catalog_count_invariants import validate
from collect_omics_review import evidence_pointer
from illumina_study_catalog import update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs
from variant_annotation_source_review import primary_anchor, verify

ROOT, META, DATA, SUMS, REGISTRY = (
    previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
)
BASE = "e7a906c535b55599b56cd4090ff823686b0370a7"
SOURCE = "docs/literature/variant-annotation-studies/SOURCE-ROLES.json"
GUIDE = "variant-annotation-studies.md"
ADDITIONS = {"annovar": {"P075"}, "revel": {"P091", "P172"}, "alphamissense": {"P091", "P154", "P204"}}
COMPARISONS = {"revel": {"P091", "P103"}, "alphamissense": {"P091", "P103", "P141", "P154", "P204", "P232"}}


def totals():
    return dict(previous.totals(), observations=2822, reviewed_uses=2681, pending_uses=141)


def review_family(papers, tool, records, ledger):
    tid = tool["id"]
    additions = ADDITIONS[tid]
    prior = set(records) - additions
    require(prior == set(tool["papers"]) and tool["paper_count"] == len(prior), "Prior coverage differs: " + tid)
    require(tool["implementation_status"] == ("existing-adapter" if tid == "annovar" else "existing-lookup"),
            "Prior implementation changed: " + tid)
    require(not any(r["tool_id"] == tid for r in ledger["reviews"]), "Unexpected previous review: " + tid)
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        uses = [u for u in paper["tools"] if u["tool_id"] == tid]
        require(len(uses) == int(pid in prior), "Prior paper observation differs: " + pid + "/" + tid)
        if pid not in records:
            continue
        row = records[pid]
        anchor = primary_anchor(row)
        if pid in additions:
            require(row["catalog_transition"] == "new-direct-use" and row["previous_primary_paragraph_index"] is None,
                    "Unexpected new observation: " + pid)
            use = dict(tool_id=tid, tool=tool["name"])
            paper["tools"].append(use)
        else:
            use = uses[0]
            old_index = row["previous_primary_paragraph_index"]
            old = next(a for a in row["named_paragraphs"] if a["paragraph_index"] == old_index)
            require(row["catalog_transition"] == "review-pending-use" and
                    use["review_status"].startswith("source-evidence-extracted") and
                    use["evidence_paragraph_index"] == old_index and use["evidence_paragraph_sha256"] == old["paragraph_sha256"],
                    "Prior evidence differs: " + pid + "/" + tid)
            require((old_index != anchor.get("paragraph_index")) == (pid == "P103"),
                    "Unexpected change of primary evidence: " + pid)
        context = ("benchmark-or-comparison" if pid in COMPARISONS.get(tid, set()) else
                   use.get("usage_context", "reported-annotation" if tid != "annovar" else "analysis-method-description"))
        locator = paper["fulltext_url"] + " (section: " + anchor["section"] + ")"
        if "xml_id" in anchor:
            locator = paper["fulltext_url"].rstrip("/") + "/#" + anchor["xml_id"]
        fields = dict(analysis_role=row["role"], use_summary=row["use_summary"], implementation_scope_note=row["scope"],
                      evidence_paragraph_sha256=anchor["paragraph_sha256"], evidence_section=anchor["section"],
                      evidence_locator=locator, **evidence_pointer(anchor), matched_text=anchor["matched_text"],
                      usage_context=context, version_reported_near_name=row["version_reported"],
                      source_role_qualification=dict(record=SOURCE, attribution=anchor["section"]))
        ledger["reviews"].append(dict(pmcid=paper["pmcid"], doi=paper["doi"], tool_id=tid, **fields))
        use.update(fields, review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census", extraction_score=None)
        rendered[pid] = dict(row, primary=anchor)
    require(rendered.keys() == records.keys(), "Missing rendered row: " + tid)
    tool.update(papers=sorted(records), paper_count=len(records), source_roles_reviewed=len(records),
                current_documentation="docs/" + GUIDE, source_role_qualification=SOURCE)
    return tool, rendered


def transition(cache):
    before = {name: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[n]) for n in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Prior catalog differs")
    source = read(ROOT / SOURCE)
    require(verify(cache, papers) == dict.fromkeys(ADDITIONS, 10), "Named source coverage differs")
    groups = []
    for tid, records in source["roles"].items():
        tool = next(t for t in tools if t["id"] == tid)
        groups.append(review_family(papers, tool, records, ledger))
    original = json.loads(before[META[7]])["reviews"]
    require(ledger["reviews"][:len(original)] == original, "Prior ledger changed")
    summary.update(variant_annotation_study_roles=SOURCE, paper_tool_observations=sum(len(p["tools"]) for p in papers),
                   reviewed_tool_uses=len(ledger["reviews"]))
    summary["pending_tool_use_reviews"] = summary["paper_tool_observations"] - summary["reviewed_tool_uses"]
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Catalog accounting differs")
    after = {k: encode(v) for k, v in zip(keys, [papers, tools, summary, ledger])}
    notice = ("Variant annotation in 25 studies",
              "250 papers · 265 validated tool families (53 native, 212 upstream) · 2,681 reviewed observations · 141 pending observations · 196 missing labels",
              "Ten studies used ANNOVAR, ten used REVEL and ten used AlphaMissense. These overlapping groups span 24 human studies and one broomcorn millet study.",
              "Use the paper’s build, transcript, database release and threshold for each comparison. In P196, the Table S4 GRCh37 heading conflicts with the chromosome accession for Thr359Pro. Resolve the assembly before matching this variant by coordinate.",
              GUIDE, "variant-annotation-notice", "missense-predictors-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice,
                                      guide_label="Study annotations, cutoffs and source evidence"))
    # A list item has an XML id and list ordinal, independent of the section paragraph sequence.
    signature = b"function primaryEvidence(t){"
    handler = """if(t.evidence_anchor_kind==='jats-list-item-paragraph'){
return '<strong>Main article JATS list item</strong><br>'+esc(t.evidence_section)+'<br><a data-link="'+esc(t.evidence_locator)+'">XML ID '+esc(t.evidence_xml_id)+'</a> (list paragraph '+esc(t.evidence_list_paragraph_ordinal)+')<br><code>'+esc(t.evidence_paragraph_sha256)+'</code>';}"""
    require(after[META[8]].count(signature) == 1, "Browser evidence renderer differs")
    after[META[8]] = after[META[8]].replace(signature, signature + handler.encode())
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
