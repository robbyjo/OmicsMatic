"""Update individual paper uses for the complete Arriba, AUCell and Cutadapt source censuses."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import stereopy_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "9a34ccff95def94dfcc38d1407f56d9fd9f7f799"
SOURCES = {"cutadapt": "docs/literature/cutadapt-study-roles/SOURCE-ROLES.json",
           "aucell": "docs/literature/aucell-study-roles/SOURCE-ROLES.json",
           "arriba": "docs/literature/arriba/SOURCE-ROLES.json"}
ADDITIONS = {"cutadapt":15, "aucell":10, "arriba":2}


def totals():
    return dict(previous.totals(), reviewed_uses=2710, pending_uses=112)


def transition(cache):
    keys = [*META[:3], META[7]]
    before = {p:subprocess.check_output(["git","cat-file","blob",BASE+":"+p],cwd=ROOT) for p in [*META,SUMS,REGISTRY]}
    papers, tools, summary, ledger = [json.loads(before[p]) for p in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "Previous catalog differs")
    groups = []
    old_rows = list(ledger["reviews"])
    old_keys = {(r["pmcid"],r["tool_id"]) for r in old_rows}
    for tid, path in SOURCES.items():
        tool = next(t for t in tools if t["id"] == tid)
        definition = next(t for t in registry if t["id"] == tid)
        source = read(ROOT / path)
        pattern = re.compile(definition["pattern"],re.I)
        verify_roles(papers, cache, source, {tid:pattern})
        roles = source["roles"][tid]
        require(set(roles) == set(tool["papers"]), "Paper population differs for " + tid)
        pending = {p:r for p,r in roles.items() if (r["pmcid"],tid) not in old_keys}
        require(len(pending)==ADDITIONS[tid], "Unexpected open review count for " + tid)
        if tid == "cutadapt":
            require(set(pending)==set(source["pending_review_ids"]), "Historical Cutadapt review set differs")
        reviewed = review_uses(papers,ledger,tid,pending,path)
        for pid,r in roles.items():
            if pid not in reviewed:
                # Preserve the four previous individually reviewed ledger rows,
                # and point current paper summaries to the audited source census.
                paper = next(p for p in papers if p["paper_id"] == pid)
                use = next(s for s in paper["tools"] if s["tool_id"] == tid)
                anchor = next(a for a in r["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
                reviewed[pid] = dict(r, primary=anchor)
                use["source_role_census"] = path
        tool.update(source_role_qualification=path, source_roles_reviewed=len(roles))
        groups.append((tool,reviewed))
    require(ledger["reviews"][:len(old_rows)]==json.loads(before[META[7]])["reviews"], "Historic ledger rows changed")
    summary.update(reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    require(validate(papers,tools,summary,ledger,registry)==totals(), "Final catalog arithmetic differs")
    notice=("Arriba, AUCell and Cutadapt paper methods",
            "250 papers · 267 validated tool families (54 native, 213 upstream) · 2,710 reviewed observations · 112 pending observations · 194 missing labels",
            "The three source reviews cover 31 paper–tool observations. Four Cutadapt observations already had an individual review. The 27 additional reviews identify each paper’s input, reported version and use.",
            "Check the operation and software version before applying an existing command. Read demultiplexing, adapter trimming and signature scoring can require different parameters across studies.",
            "literature/HANDOVER_CURRENT.md", "arriba-aucell-cutadapt-roles", "stereopy-notice")
    after={p:encode(v) for p,v in zip(keys,[papers,tools,summary,ledger])}
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice,guide_label="Study roles and current implementation status"))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    original,updated=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,original,updated,args.apply)
    print(json.dumps(totals(),indent=2))
