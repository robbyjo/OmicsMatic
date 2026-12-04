"""Review six uses of MultiQC, DeepRVAT and RCTD in the frozen study cohort."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import infercnv_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "b9b370e880bbd3a9acf20768a06a43f41f18555a"
EXPECTED = {"multiqc": {"P032", "P050"}, "deeprvat": {"P141", "P154"}, "rctd": {"P055", "P117"}}


def totals():
    return dict(previous.totals(), reviewed_uses=2737, pending_uses=92)


def transition(cache):
    before = {p:subprocess.check_output(["git","cat-file","blob",BASE+":"+p],cwd=ROOT) for p in [*META,SUMS,REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[p]) for p in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous inventory changed")
    groups = []
    for tid, expected in EXPECTED.items():
        tool = next(t for t in tools if t["id"] == tid)
        definition = next(t for t in registry if t["id"] == tid)
        path = f"docs/literature/{tid}/SOURCE-ROLES.json"
        census = read(ROOT / path)
        verify_roles(papers, cache, census, {tid: re.compile(definition["pattern"], re.I)})
        entries = census["roles"][tid]
        direct = {k:v for k,v in entries.items() if v["review_disposition"] == "direct"}
        require(set(direct) == expected == set(tool["papers"]), "Paper membership differs for " + tid)
        if tid == "deeprvat":
            require(set(entries)-set(direct) == {"P204"}, "Changed discussion-only use")
        rows = review_uses(papers, ledger, tid, direct, path)
        tool.update(source_role_qualification=path, source_roles_reviewed=len(direct))
        groups.append((tool, rows))
    summary.update(reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Review totals changed unexpectedly")
    after = {p:encode(v) for p,v in zip(keys,(papers,tools,summary,ledger))}
    notice = ("Quality reports, rare-variant scores and spatial cell mixtures",
              "250 papers · 270 validated tool families (55 native, 215 upstream) · 2,737 reviewed observations · 92 pending observations · 196 missing labels",
              "Six study-specific reviews identify tool versions, benchmark participants, spatial reference populations and software modifications.",
              "The brain atlas changed the RCTD solver. The adrenal atlas used two modes of the standard package. DeepRVAT benchmark groups also differed across methods.",
              "multiqc-deeprvat-rctd-studies.md", "multiqc-deeprvat-rctd-notice", "infercnv-implementation-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice,
                                      guide_label="Study roles and validation scope"))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args=parser.parse_args()
    old,new=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
